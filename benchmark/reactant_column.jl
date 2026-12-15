# Launched by annual_column.jl in the isolated Reactant environment.
using Serialization
import CUDA
using Adapt, Agate, Enzyme, OceanBioME, Oceananigans, Reactant
using Agate: Onyx
using Agate.Runtime: active_parameters, parameterized
using Oceananigans.Architectures: ReactantState
using Oceananigans.Fields: interior
using Oceananigans.TimeSteppers: first_time_step!

include(pkgdir(Agate, "examples", "column_helpers.jl"))
include("column_ad.jl")
using .OnyxColumn: make_column

const ReactantColumn = Oceananigans.AbstractModel{<:Any,<:ReactantState}

function save_profiles!(profiles, model, i)
    profiles[i, :, 1] = vec(interior(model.tracers.P_1))
    profiles[i, :, 2] = vec(interior(model.tracers.P_2))
    return nothing
end

# Initialise the time stepper once before tracing the remaining hourly steps.
function OnyxColumn.record_profiles!(profiles, model::ReactantColumn, settings)
    (; Δt, nsteps) = settings
    save_profiles!(profiles, model, 1)
    first_time_step!(model, Δt)
    save_profiles!(profiles, model, 2)
    Reactant.@trace track_numbers = false for step in 2:nsteps
        time_step!(model, Δt; callbacks=())
        save_profiles!(profiles, model, step + 1)
    end
    return nothing
end

function OnyxColumn.cumulative_export!(model::ReactantColumn, settings)
    (; Δt, nsteps, spinup_steps, sinking_speed, export_index) = settings
    # The first step belongs to the spin-up. Reduce the single cell at 100 m
    # without transferring a scalar to the host inside the loop.
    first_time_step!(model, Δt)
    total = zero(model.clock.time)
    Reactant.@trace track_numbers = false for step in 2:nsteps
        time_step!(model, Δt; callbacks=())
        flux = sinking_speed * sum(view(interior(model.tracers.D), :, :, export_index))
        total += ifelse(step > spinup_steps, Δt * flux, 0.0)
    end
    return total
end

function column_arguments(bgc, grid, active, settings)
    # The compiled objective overwrites the initial runtime values from its inputs.
    runtime = parameterized(
        bgc, copy(active.runtime_parameters.values); active_parameters=active
    )
    model = make_column(Reactant.to_rarray(Adapt.adapt(Array, runtime)), grid)
    inputs = Reactant.to_rarray(active.values)
    parameter_map = Reactant.to_rarray(active.parameter_map)
    return model, inputs, parameter_map, settings
end

function evaluate(compiled, args, mode)
    model, _, _, settings = args
    value, derivative = @time "Compiled column" compiled(args...)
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
    args = column_arguments(bgc, grid, active, settings)
    compiled = @time "Reactant compilation" Reactant.@compile raise = true raise_first =
        true sync = true f(args...)
    first_run = @time "First call and output transfer" evaluate(compiled, args, mode)
    output = @time "Warm annual AD including preparation and transfers" begin
        warm_args = column_arguments(bgc, grid, active, settings)
        evaluate(compiled, warm_args, mode)
    end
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
