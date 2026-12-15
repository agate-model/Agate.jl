# Run each mode in a fresh process, e.g. julia --project=benchmark benchmark/annual_column.jl forward
# Append cpu or gpu to compare against Reactant in its isolated environment.
using Serialization
using Agate
using Agate: Onyx
using Agate.Runtime: active_parameters, realize_parameters, parameterized, ode_problem
using BenchmarkTools
using Enzyme
import OceanBioME
using Oceananigans
using Oceananigans.Units: day, hour

length(ARGS) in (1, 2) &&
first(ARGS) in ("forward", "reverse") &&
(length(ARGS) == 1 || last(ARGS) in ("cpu", "gpu")) ||
    error("Usage: annual_column.jl forward|reverse [cpu|gpu]")
const MODE = first(ARGS)

include(pkgdir(Agate, "examples", "column_helpers.jl"))
include("column_ad.jl")
using .OnyxColumn:
    INITIAL_TRACERS, column_PAR, make_column, profiles_at_ratio, export_at_inputs

const SELECTION = if MODE == "forward"
    (; optimum_predator_prey_ratio=(:Z_1,))
else
    (;
        maximum_growth_rate=(; prefactor=true),
        maximum_predation_rate=(; prefactor=true),
        detritus_remineralization=true,
        optimum_predator_prey_ratio=(:Z_1,),
    )
end

select_inputs(bgc) = active_parameters(bgc; SELECTION...)

# Run Reactant first so its compiler and buffers are released before native AD.
function reactant_year(backend, config)
    project = joinpath(@__DIR__, "..", "test", "gpu", "reactant")
    script = joinpath(@__DIR__, "reactant_column.jl")
    return mktempdir() do dir
        serialize(joinpath(dir, "config"), config)
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$project $script $backend $dir`
        run(addenv(cmd, "JULIA_LOAD_PATH" => (Sys.iswindows() ? "@;@stdlib" : "@:@stdlib")))
        return deserialize(joinpath(dir, "result"))
    end
end

function check_reactant(native, traced)
    errors = map(native, traced) do a, b
        @assert size(a) == size(b)
        @assert all(isapprox.(a, b; rtol=1e-8, atol=1e-10))
        return maximum(abs, a .- b)
    end
    return println(
        "Maximum absolute differences from native AD (output, sensitivity) = ", errors
    )
end

function annual_ad(bgc, active, grid, settings)
    p = realize_parameters(active, active.values)
    runtime = parameterized(bgc, p; active_parameters=active)
    model = make_column(runtime, grid)
    evaluate = MODE == "forward" ? forward_profiles : adjoint_export
    output = evaluate(model, active.values, active.parameter_map, settings)
    @assert model.clock.iteration == settings.nsteps
    return output
end

function ordinary_year(active, grid, sinking, settings)
    if MODE == "forward"
        return profiles_at_ratio(only(active.values), grid, sinking.D, settings)
    end
    return export_at_inputs(active.values, grid, settings)
end

function report(label, trial)
    t = median(trial)
    return println("$label median_ns=$(t.time) bytes=$(t.memory) allocations=$(t.allocs)")
end

println("Onyx $MODE CPU $(Sys.CPU_NAME) threads=$(Threads.nthreads()) Julia $VERSION")
for package in (Agate, Oceananigans, OceanBioME, Enzyme, BenchmarkTools)
    println(nameof(package), " ", pkgversion(package))
end
grid_options = (; size=20, z=(-200, 0), topology=(Flat, Flat, Bounded))
grid = RectilinearGrid(; grid_options...)
sinking = (; D=2 / day)
settings = (; Δt=hour, nsteps=round(Int, 365day / hour))
if MODE == "reverse"
    settings = (;
        settings...,
        spinup_steps=round(Int, 120day / hour),
        sinking_speed=sinking.D,
        export_index=11,
    )
end
println(eltype(grid), " ", size(grid), " ", settings)
flush(stdout)

if length(ARGS) == 2
    config = (; mode=MODE, grid_options, sinking, settings, selection=SELECTION)
    traced = reactant_year(last(ARGS), config)
end

bgc = @time "Onyx construction" @eval Onyx.construct(; grid, sinking_tracers=sinking)
active = @time "Map preparation" @eval select_inputs(bgc)
println("metadata_bytes=", Base.summarysize(bgc.metadata))
println("map_bytes=", Base.summarysize(active.parameter_map))
println("inputs=", active.labels)
flush(stdout)

# Include first-call compilation in the timings. Each invocation starts a new column.
GC.gc()
first_run = @time "First annual AD" @eval annual_ad(bgc, active, grid, settings)
flush(stdout)
GC.gc()
warm = @time "Warm annual AD" annual_ad(bgc, active, grid, settings)
@assert all(isapprox.(first_run, warm))
@assert all(isfinite, last(warm))
println("Peak RSS through annual AD (bytes) = ", Sys.maxrss())
flush(stdout)

if length(ARGS) == 2
    @assert active.labels == traced.labels
    check_reactant(warm, traced.output)
end

# Rebuild the ordinary model from scientific inputs, independently of the active map.
reference = @time "First ordinary year" @eval ordinary_year(active, grid, sinking, settings)
@assert isapprox(first(warm), reference; rtol=1e-8, atol=MODE == "forward" ? 1e-10 : 0.0)
@time "Warm ordinary year" ordinary_year(active, grid, sinking, settings)
if MODE == "forward"
    println(
        "Max absolute sensitivity by field = ", maximum.(abs, eachslice(last(warm); dims=3))
    )
else
    println("Cumulative export = ", first(warm), " elasticities = ", last(warm))
end
flush(stdout)

construction = @benchmark Onyx.construct(; grid=$grid, sinking_tracers=$sinking) samples =
    10 evals = 1
report("Construction", construction)
report("Map preparation", @benchmark select_inputs($bgc) samples = 10 evals = 1)
inputs = active.values
report(
    "Realization", @benchmark realize_parameters($active, $inputs) samples = 100 evals = 1
)

# One local biological RHS, independent of transport and vertical mixing.
auxiliary = (; PAR=column_PAR(0, 0))
p = realize_parameters(active, inputs)
problem = ode_problem(bgc, INITIAL_TRACERS, day; p, active_parameters=active, auxiliary)
du = similar(problem.u0)
rhs = @benchmark $(problem.f)($du, $(problem.u0), $p, 0.0) samples = 100 evals = 100
@assert all(isfinite, du)
report("RHS", rhs)

# Time the second step from the same initial conditions in every sample.
function started_column(bgc, grid)
    model = make_column(bgc, grid)
    time_step!(model, hour)
    return model
end
step_trial = @benchmark time_step!(model, hour) setup = (
    model = started_column($bgc, $grid)
) samples = 10 evals = 1
report("Column step", step_trial)
println("Peak process RSS (bytes) = ", Sys.maxrss())
