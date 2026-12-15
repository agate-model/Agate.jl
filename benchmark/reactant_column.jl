# Launched by annual_column.jl in the isolated Reactant environment.
using Serialization
import CUDA
using Adapt, Agate, Enzyme, OceanBioME, Oceananigans, Reactant
using Agate: Onyx
using Agate.Runtime: active_parameters, parameterized
using Oceananigans.Architectures: ReactantState
using Oceananigans.Fields: interior
using Oceananigans.Models: reset!

include(pkgdir(Agate, "examples", "column_helpers.jl"))
include("column_ad.jl")
using .OnyxColumn: INITIAL_TRACERS, make_column

const ReactantColumn = Oceananigans.AbstractModel{<:Any,<:ReactantState}

function save_profiles!(sim, profiles)
    model = sim.model
    i = model.clock.iteration + 1
    profiles[i, :, 1] = vec(interior(model.tracers.P_1))
    profiles[i, :, 2] = vec(interior(model.tracers.P_2))
    return nothing
end

function accumulate_export!(sim, parameters)
    (; total, settings) = parameters
    (; Δt, spinup_steps, sinking_speed, export_index) = settings
    model = sim.model
    flux = sinking_speed * sum(view(interior(model.tracers.D), :, :, export_index))
    total .+= ifelse(model.clock.iteration > spinup_steps, Δt * flux, 0.0)
    return nothing
end

# Reactant traces the simulation and its callback once. Restore the evolving
# fields on every call, leaving the prescribed light field untouched.
function simulate!(model, settings, callback, parameters)
    set!(model; u=0.0, v=0.0, INITIAL_TRACERS...)
    sim = Simulation(model; Δt=settings.Δt, stop_iteration=settings.nsteps, verbose=false)
    add_callback!(sim, callback, IterationInterval(1); parameters)
    run!(sim)
    return nothing
end

function OnyxColumn.record_profiles!(profiles, model::ReactantColumn, settings)
    simulate!(model, settings, save_profiles!, profiles)
    return nothing
end

function OnyxColumn.cumulative_export!(model::ReactantColumn, settings)
    total = similar(parent(model.tracers.D), 1)
    fill!(total, 0.0)
    simulate!(model, settings, accumulate_export!, (; total, settings))
    return sum(total)
end

function prepare_column(bgc, grid, active)
    # The compiled objective overwrites the initial runtime values from its inputs.
    runtime = parameterized(
        bgc, copy(active.runtime_parameters.values); active_parameters=active
    )
    model = make_column(Reactant.to_rarray(Adapt.adapt(Array, runtime)), grid)
    parameter_map = Reactant.to_rarray(active.parameter_map)
    return model, parameter_map
end

function evaluate(compiled, model, inputs, parameter_map, settings, mode)
    reset!(model.clock)
    values = Reactant.to_rarray(inputs)
    value, derivative = @time "Compiled column" compiled(
        model, values, parameter_map, settings
    )
    @assert Int(model.clock.iteration) == settings.nsteps
    @assert Float64(model.clock.time) == settings.nsteps * settings.Δt
    return (mode == "forward" ? Array(value) : Float64(value)), Array(derivative)
end

function run_column(config)
    (; mode, grid_options, sinking, selection, settings) = config
    host_grid = RectilinearGrid(; grid_options...)
    bgc = Onyx.construct(; grid=host_grid, sinking_tracers=sinking)
    active = active_parameters(bgc; selection...)
    grid = RectilinearGrid(ReactantState(), Float64; grid_options...)
    f = mode == "forward" ? forward_profiles : adjoint_export
    model, parameter_map = @time "Reactant column preparation" prepare_column(
        bgc, grid, active
    )
    inputs = Reactant.to_rarray(active.values)
    compiled = @time "Reactant compilation" Reactant.@compile raise = true raise_first =
        true sync = true f(model, inputs, parameter_map, settings)
    first_run = @time "First annual AD including reset and transfers" evaluate(
        compiled, model, active.values, parameter_map, settings, mode
    )
    output = @time "Warm annual AD including reset and transfers" evaluate(
        compiled, model, active.values, parameter_map, settings, mode
    )
    @assert all(isapprox.(first_run, output))
    println("Reactant peak host RSS (bytes) = ", Sys.maxrss())
    return (; labels=active.labels, output)
end

backend, directory = ARGS
backend == "gpu" && !CUDA.functional() && error("CUDA GPU is unavailable")
Reactant.set_default_backend(backend)
config = deserialize(joinpath(directory, "config"))
println("Onyx ", config.mode, " Reactant ", backend, " Julia ", VERSION)
for package in (Agate, Oceananigans, OceanBioME, Enzyme, Reactant, CUDA)
    println(nameof(package), " ", pkgversion(package))
end
println("Devices: ", join(string.(Reactant.addressable_devices()), ", "))
flush(stdout)
result = run_column(config)
serialize(joinpath(directory, "result"), result)
