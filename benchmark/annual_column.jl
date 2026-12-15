# Run each mode in a fresh process, e.g. julia --project=benchmark benchmark/annual_column.jl forward
using Agate
using Agate: Onyx
using Agate.Library.Allometry: AllometricParam, PowerLaw
using Agate.Runtime: active_parameters, realize_parameters, parameterized, ode_problem
using BenchmarkTools
using Enzyme
using OceanBioME: OceanBioME, Biogeochemistry, PrescribedPhotosyntheticallyActiveRadiation
using Oceananigans
using Oceananigans.Fields: FunctionField
using Oceananigans.Units: day, hour

length(ARGS) == 1 && only(ARGS) in ("forward", "reverse") ||
    error("Specify forward or reverse")
const MODE = only(ARGS)

# Reuse the tutorial's functions without executing its top-level simulation or plotting.
example = pkgdir(Agate, "examples", "$(MODE)_mode_ad_column.jl")
Base.include(@__MODULE__, example) do expr
    inline = Meta.isexpr(expr, :macrocall) && first(expr.args) === Symbol("@inline")
    return Meta.isexpr(expr, :function) || inline ? expr : nothing
end

function select_inputs(bgc)
    MODE == "forward" && return active_parameters(bgc; optimum_predator_prey_ratio=(:Z_1,))
    return active_parameters(
        bgc;
        maximum_growth_rate=(; prefactor=true),
        maximum_predation_rate=(; prefactor=true),
        detritus_remineralization=true,
        optimum_predator_prey_ratio=(:Z_1,),
    )
end

function forward_profiles(model, active, settings)
    profiles = zeros(settings.nsteps + 1, model.grid.Nz, 2)
    sensitivity = zero(profiles)
    Enzyme.autodiff(
        Enzyme.set_runtime_activity(Enzyme.Forward),
        simulate!,
        Enzyme.Const,
        Enzyme.Duplicated(profiles, sensitivity),
        Enzyme.Duplicated(active.values, [1.0]),
        Enzyme.Duplicated(model, Enzyme.make_zero(model)),
        Enzyme.Const(active.parameter_map),
        Enzyme.Const(settings),
    )
    return profiles, sensitivity
end

function adjoint_export(model, active, p, settings)
    mode = Enzyme.set_runtime_activity(Enzyme.set_strong_zero(Enzyme.ReverseWithPrimal))
    result = Enzyme.gradient(mode, active_export!, copy(p), model, Enzyme.Const(settings))
    gradient = Enzyme.gradient(
        mode,
        weighted_parameters,
        copy(active.values),
        Enzyme.Const(active.parameter_map),
        Enzyme.Const(result.derivs[1]),
    ).derivs[1]
    return result.val, active.values .* gradient ./ result.val
end

function annual_ad(bgc, active, grid, settings)
    p = realize_parameters(active, active.values)
    runtime = parameterized(bgc, p; active_parameters=active)
    model = make_column(runtime, grid)
    output = if MODE == "forward"
        forward_profiles(model, active, settings)
    else
        adjoint_export(model, active, p, settings)
    end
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
grid = RectilinearGrid(; size=(1, 1, 20), extent=(20, 20, 200))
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
state = (; N=7.0, P_1=0.01, P_2=0.02, Z_1=0.03, Z_2=0.03, D=0.01)
auxiliary = (; PAR=column_PAR(0, 0, 0, 0))
p = realize_parameters(active, inputs)
problem = ode_problem(bgc, state, day; p, active_parameters=active, auxiliary)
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
