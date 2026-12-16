# julia --project=benchmark benchmark/annual_column.jl forward|reverse [cpu|gpu] [--check]
# --check compares one direction with two extra native CPU simulations.
import CUDA, Reactant
using Agate
using Agate: Onyx
using Agate.Runtime: active_parameters, realize_parameters, parameterized, ode_problem
using BenchmarkTools
using Enzyme
import OceanBioME
using Oceananigans
using Oceananigans.Models: reset!
using Oceananigans.Units: day, hour

const CHECK = "--check" in ARGS
args = filter(!=("--check"), ARGS)
length(args) in (1, 2) &&
first(args) in ("forward", "reverse") &&
(length(args) == 1 || last(args) in ("cpu", "gpu")) ||
    error("Usage: annual_column.jl forward|reverse [cpu|gpu] [--check]")
const MODE = first(args)
const BACKEND = get(args, 2, "cpu")
BACKEND == "gpu" && !CUDA.functional() && error("CUDA GPU is unavailable")
Reactant.set_default_backend(BACKEND)

include(pkgdir(Agate, "examples", "column_helpers.jl"))
using .OnyxColumn:
    INITIAL_TRACERS,
    column_PAR,
    make_column,
    prepare_column,
    forward_profiles,
    export_gradient,
    run_column!,
    save_profiles!,
    cumulative_export!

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

function annual_ad(bgc, active, grid_options, settings)
    model, inputs, parameter_map = @time "Column preparation" prepare_column(
        bgc, active, grid_options
    )
    f = MODE == "forward" ? forward_profiles : export_gradient
    compiled = @time "Reactant compilation" Reactant.@compile raise = true raise_first =
        true sync = true f(model, inputs, parameter_map, settings)
    function evaluate()
        reset!(model.clock)
        value, derivative = compiled(model, inputs, parameter_map, settings)
        @assert Int(model.clock.iteration) == settings.nsteps
        @assert Float64(model.clock.time) == settings.nsteps * settings.Δt
        return (MODE == "forward" ? Array(value) : Float64(value)), Array(derivative)
    end
    first_run = @time "First annual AD" evaluate()
    warm = @time "Warm annual AD" evaluate()
    @assert all(isapprox.(first_run, warm))
    @assert all(isfinite, last(warm))
    return warm
end

function ordinary_year(bgc, grid, settings)
    model = make_column(bgc, grid)
    MODE == "reverse" && return cumulative_export!(model, settings)
    profiles = zeros(settings.nsteps + 1, grid.Nz, 2)
    run_column!(model, settings, save_profiles!, profiles)
    return profiles
end

function check_direction(bgc, grid, settings, active, derivative)
    # Scale each perturbation to its input, since the rates and size ratio differ in units.
    x = active.values
    direction = [isodd(i) ? x[i] : -x[i] for i in eachindex(x)]
    function objective(inputs)
        p = realize_parameters(active, inputs)
        runtime = parameterized(bgc, p; active_parameters=active)
        return ordinary_year(runtime, grid, settings)
    end
    h = 1e-6
    fd = (objective(x + h * direction) - objective(x - h * direction)) / (2h)
    ad = MODE == "forward" ? derivative * only(direction) : sum(derivative .* direction)
    @assert isapprox(ad, fd; rtol=1e-3, atol=1e-8)
    return println("Maximum absolute directional error = ", maximum(abs, ad .- fd))
end

function report(label, trial)
    t = median(trial)
    return println("$label median_ns=$(t.time) bytes=$(t.memory) allocations=$(t.allocs)")
end

println("Onyx $MODE Reactant $BACKEND Julia $VERSION")
println("Devices: ", join(string.(Reactant.addressable_devices()), ", "))
for package in (Agate, Oceananigans, OceanBioME, Enzyme, Reactant, CUDA, BenchmarkTools)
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

bgc = @time "Onyx construction" @eval Onyx.construct(; grid, sinking_tracers=sinking)
active = @time "Map preparation" @eval select_inputs(bgc)
println("metadata_bytes=", Base.summarysize(bgc.metadata))
println("map_bytes=", Base.summarysize(active.parameter_map))
println("inputs=", active.labels)
flush(stdout)

value, derivative = annual_ad(bgc, active, grid_options, settings)
println("Peak RSS through annual AD (bytes) = ", Sys.maxrss())
flush(stdout)

reference = @time "First ordinary year" ordinary_year(bgc, grid, settings)
@assert isapprox(value, reference; rtol=1e-8, atol=MODE == "forward" ? 1e-10 : 0.0)
@time "Warm ordinary year" ordinary_year(bgc, grid, settings)
if MODE == "forward"
    println(
        "Max absolute sensitivity by field = ", maximum.(abs, eachslice(derivative; dims=3))
    )
else
    println(
        "Cumulative export = ",
        value,
        " elasticities = ",
        active.values .* derivative ./ value,
    )
end
CHECK && check_direction(bgc, grid, settings, active, derivative)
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
    set!(model; INITIAL_TRACERS...)
    time_step!(model, hour)
    return model
end
step_trial = @benchmark time_step!(model, hour) setup = (
    model = started_column($bgc, $grid)
) samples = 10 evals = 1
report("Column step", step_trial)
println("Peak process RSS (bytes) = ", Sys.maxrss())
