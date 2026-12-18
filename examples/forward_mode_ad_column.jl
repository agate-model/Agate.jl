# # [Forward-mode AD in a 1D water column](@id forward_mode_ad_column_example)
#
# In this example we will use forward-mode automatic differentiation (AD)
# to estimate how a change in zooplankton prey preference affects
# phytoplankton biomass in [Onyx](@ref Onyx). We will plot the response
# of both size classes over a year in the [BATS-like 1D column](@ref bats_column_setup).

using Agate
using Agate: Onyx
using Agate.Runtime: active_parameters, parameterized
using Oceananigans
using Oceananigans.Architectures: ReactantState
using Oceananigans.Fields: interior
using Oceananigans.Units: day, hour
import Adapt, CUDA, Enzyme, Reactant

# ## Prepare the column

# We use `prepare_column` to set up the model with Reactant.jl. Agate's
# `parameter_map` converts the preferred predator-to-prey diameter ratio
# into [palatability values](@ref predator_prey_palatability_example) for each prey size.

function prepare_column(bgc, active, grid_options)
    grid = RectilinearGrid(ReactantState(), Float64; grid_options...)
    runtime = parameterized(
        bgc, copy(active.runtime_parameters.values); active_parameters=active
    )
    model = make_column(Reactant.to_rarray(Adapt.adapt(Array, runtime)), grid)
    inputs = Reactant.to_rarray(active.values)
    parameter_map = Reactant.to_rarray(active.parameter_map)
    return model, inputs, parameter_map
end
nothing #hide

# ## Record phytoplankton biomass
#
# To compare the two size classes at each depth, we record the biomass
# of small (`P_1`) and large (`P_2`) phytoplankton.

function save_profiles!(simulation, profiles)
    model = simulation.model
    i = model.clock.iteration + 1
    profiles[i, :, 1] = vec(interior(model.tracers.P_1))
    profiles[i, :, 2] = vec(interior(model.tracers.P_2))
    return nothing
end
nothing #hide

# We ask Oceananigans to call `save_profiles!` at the start of the
# simulation and after each hourly time step.

function phytoplankton_profiles!(model, settings)
    profiles = similar(parent(model.tracers.P_1), settings.nsteps + 1, model.grid.Nz, 2)
    set!(model; u=0.0, v=0.0, settings.initial_tracers...)
    simulation = Simulation(
        model; Δt=settings.Δt, stop_iteration=settings.nsteps, verbose=false
    )
    add_callback!(simulation, save_profiles!, IterationInterval(1); parameters=profiles)
    run!(simulation)
    return profiles
end
nothing #hide

# ## Calculate the sensitivity to prey preference
#
# We update the palatability values inside `active_profiles!` so that
# the calculation includes the effect of prey preference on grazing.

function active_profiles!(inputs, model, parameter_map, settings)
    runtime = model.biogeochemistry.underlying_biogeochemistry
    copyto!(runtime.parameters.p, parameter_map(inputs))
    return phytoplankton_profiles!(model, settings)
end
nothing #hide

# We use Enzyme.jl in forward mode to calculate how this one trait
# affects biomass at every depth and time.

function forward_profiles(model, inputs, parameter_map, settings)
    sensitivity, profiles = Enzyme.autodiff(
        Enzyme.set_runtime_activity(Enzyme.ForwardWithPrimal),
        active_profiles!,
        Enzyme.Duplicated,
        Enzyme.Duplicated(inputs, one.(inputs)),
        Enzyme.Duplicated(model, Enzyme.make_zero(model)),
        Enzyme.Const(parameter_map),
        Enzyme.Const(settings),
    )
    return profiles, sensitivity
end
nothing #hide

if isinteractive() || abspath(PROGRAM_FILE) == @__FILE__ #src
    # ## Run the simulation
    #
    # We use the same seasonal light and mixing as in
    # [Onyx in a 1D column](@ref 1D_column_example).

    include(pkgdir(Agate, "examples", "column_helpers.jl"))
    using .ColumnExample: make_column

    # We select the preferred diameter ratio of the smaller grazer, `Z_1`,
    # and keep the preference of `Z_2` fixed. Increasing the ratio shifts
    # the preference of `Z_1` towards smaller prey.

    grid_options = (; size=20, z=(-200, 0), topology=(Flat, Flat, Bounded))
    grid = RectilinearGrid(; grid_options...)
    sinking_speed = 2 / day
    initial_tracers = (; N=7.0, P_1=0.01, P_2=0.02, Z_1=0.03, Z_2=0.03, D=0.01) # mmol N m⁻³
    Δt = hour
    nsteps = round(Int, 365day / Δt)
    settings = (; Δt, nsteps, initial_tracers)

    bgc = Onyx.construct(; grid, sinking_tracers=(; D=sinking_speed))
    active = active_parameters(bgc; optimum_predator_prey_ratio=(:Z_1,))
    ratio = only(active.values)
    nothing #hide

    # This CPU example requires the CUDA.jl package. No GPU is needed.

    Reactant.set_default_backend("cpu")
    model, inputs, parameter_map = prepare_column(bgc, active, grid_options)
    nothing #hide

    # We run the column for one year to capture the full seasonal cycle.

    compiled_profiles = Reactant.@compile raise = true raise_first = true sync = true forward_profiles(
        model, inputs, parameter_map, settings
    )
    profiles, sensitivity = map(
        Array, compiled_profiles(model, inputs, parameter_map, settings)
    )
    nothing #hide

    # ## Plot biomass and sensitivity
    #
    # First we plot biomass for each size class at the default ratio of 10.

    using CairoMakie
    include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
    using .AgateExamplePlots: plot_tracer_depth_time

    function profile_fields(data)
        return @views (; P_1=data[:, :, 1], P_2=data[:, :, 2])
    end

    times = (0:nsteps) .* (Δt / day)
    plot_tracer_depth_time(times, grid, profile_fields(profiles))

    # ### Sensitivity to the predator-to-prey ratio

    # We scale the sensitivity by the default ratio. To estimate the
    # [change in biomass](@ref parameter_elasticity) for a 1% increase
    # from 10 to 10.1, multiply the plotted values by 0.01.
    #
    # Red indicates an increase in biomass and blue a decrease.

    sensitivities = map(field -> ratio .* field, profile_fields(sensitivity))
    plot_tracer_depth_time(
        times,
        grid,
        sensitivities;
        colormap=:balance,
        symmetric=true,
        title="Sensitivity to predator–prey size ratio",
    )
    # See the [reverse-mode example](@ref reverse_mode_ad_column_example)
    # to compare the effects of several parameters on annual nitrogen export.
end #src
