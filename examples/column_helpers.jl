# Numerical functions shared by the annual Onyx tutorials and their benchmark.
module OnyxColumn

import CUDA # Oceananigans kernel compilation also uses CUDA.jl on CPU.
using Adapt, Enzyme, Reactant
using Agate.Runtime: parameterized
using Oceananigans.Architectures: ReactantState
using OceanBioME: Biogeochemistry, PrescribedPhotosyntheticallyActiveRadiation
using Oceananigans
using Oceananigans.Fields: FunctionField, interior
using Oceananigans.Units: day

const INITIAL_TRACERS = (; N=7.0, P_1=0.01, P_2=0.02, Z_1=0.03, Z_2=0.03, D=0.01)

@inline column_PAR(z, t) = (2 + 60 * (1 - cos(2π * t / (365day)))) * exp(0.05z)

@inline mixed_layer_depth(t) = -(15 + 125 * (1 + cos(2π * t / (365day))) / 2)

@inline seasonal_diffusivity(z, t) =
    1e-4 + 5e-3 * (1 + tanh((z - mixed_layer_depth(t)) / 10)) / 2

function make_column(bgc, grid)
    clock = Clock(grid)
    # OceanBioME refreshes PAR on each model update, keeping the seasonal calculation
    # out of the tracer kernels compiled by Reactant.
    PAR = Field(FunctionField{Center,Center,Center}(column_PAR, grid; clock); compute=false)
    biology = Biogeochemistry(
        bgc; light_attenuation=PrescribedPhotosyntheticallyActiveRadiation(PAR)
    )
    closure = ScalarDiffusivity(; ν=seasonal_diffusivity, κ=seasonal_diffusivity)
    return HydrostaticFreeSurfaceModel(grid; clock, biogeochemistry=biology, closure)
end

# Keep model metadata on the host. Only the numerical model, inputs and map are traced.
function prepare_column(bgc, active, grid_options)
    grid = RectilinearGrid(ReactantState(), Float64; grid_options...)
    runtime = parameterized(
        bgc, copy(active.runtime_parameters.values); active_parameters=active
    )
    model = make_column(Reactant.to_rarray(Adapt.adapt(Array, runtime)), grid)
    return model,
    Reactant.to_rarray(active.values),
    Reactant.to_rarray(active.parameter_map)
end

# Restore the evolving fields on each run, leaving prescribed light untouched.
# Oceananigans records the initial state and each completed step.
function run_column!(model, settings, record!, parameters)
    set!(model; u=0.0, v=0.0, INITIAL_TRACERS...)
    simulation = Simulation(
        model; Δt=settings.Δt, stop_iteration=settings.nsteps, verbose=false
    )
    add_callback!(simulation, record!, IterationInterval(1); parameters)
    run!(simulation)
    return nothing
end

function save_profiles!(simulation, profiles)
    model = simulation.model
    i = model.clock.iteration + 1
    profiles[i, :, 1] = vec(interior(model.tracers.P_1))
    profiles[i, :, 2] = vec(interior(model.tracers.P_2))
    return nothing
end

function simulate_profiles!(profiles, input_values, model, parameter_map, settings)
    runtime = model.biogeochemistry.underlying_biogeochemistry
    copyto!(runtime.parameters.p, parameter_map(input_values))
    run_column!(model, settings, save_profiles!, profiles)
    return nothing
end

# The downward flux at 100 m uses the sinking detritus concentration in the
# cell immediately above the interface.

@inline export_flux(model, settings) =
    settings.sinking_speed *
    sum(view(interior(model.tracers.D), :, :, settings.export_index))

function accumulate_export!(simulation, parameters)
    model = simulation.model
    (; total, settings) = parameters
    flux = export_flux(model, settings)
    # The initial callback at time zero covers no elapsed time.
    total .+= ifelse(model.clock.iteration > 0, settings.Δt * flux, 0.0)
    return nothing
end

function cumulative_export!(model, settings)
    total = similar(parent(model.tracers.D), 1)
    fill!(total, 0.0)
    run_column!(model, settings, accumulate_export!, (; total, settings))
    return sum(total)
end

function active_export!(input_values, model, parameter_map, settings)
    runtime = model.biogeochemistry.underlying_biogeochemistry
    copyto!(runtime.parameters.p, parameter_map(input_values))
    return cumulative_export!(model, settings)
end

function forward_profiles(model, inputs, parameter_map, settings)
    profiles = similar(inputs, settings.nsteps + 1, model.grid.Nz, 2)
    sensitivity = zero(profiles)
    Enzyme.autodiff(
        Enzyme.set_runtime_activity(Enzyme.Forward),
        simulate_profiles!,
        Enzyme.Const,
        Enzyme.Duplicated(profiles, sensitivity),
        Enzyme.Duplicated(inputs, one.(inputs)),
        Enzyme.Duplicated(model, Enzyme.make_zero(model)),
        Enzyme.Const(parameter_map),
        Enzyme.Const(settings),
    )
    return profiles, sensitivity
end

function export_gradient(model, inputs, parameter_map, settings)
    mode = Enzyme.set_runtime_activity(Enzyme.set_strong_zero(Enzyme.ReverseWithPrimal))
    result = Enzyme.gradient(
        mode,
        active_export!,
        inputs,
        model,
        Enzyme.Const(parameter_map),
        Enzyme.Const(settings),
    )
    return result.val, result.derivs[1]
end

end # module
