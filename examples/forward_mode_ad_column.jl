# # [Forward-mode AD in a 1D water column](@id forward_mode_ad_column_example)
#
# A predator's preferred prey size influences the distribution of
# phytoplankton throughout the water column. Forward-mode automatic
# differentiation propagates a single trait perturbation through the ecosystem
# and returns sensitivities at every saved depth and time.
#
# We use the same Onyx ecosystem, seasonal light and mixing, and hourly
# time steps as the
# [reverse-mode column](@ref reverse_mode_ad_column_example).
# Here the output is a pair of phytoplankton concentration fields rather than
# a scalar cumulative export objective.

using Agate
using Agate: Onyx
using Agate.Runtime: active_parameters, parameterized
using Oceananigans
using Oceananigans.Architectures: ReactantState
using Oceananigans.Fields: interior
using Oceananigans.Units: day, hour
import Adapt, CUDA, Enzyme, Reactant

# CUDA.jl is used for kernel compilation even on the CPU.

# ## Prepare the Reactant column
#
# Select active parameters on the CPU. Build the grid on the
# Reactant backend and transfer the numerical model, active values and
# parameter map. The scientific metadata stays on the host.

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

# ## Record the phytoplankton profiles
#
# Oceananigans calls `save_profiles!` at time zero and after each step.
# The two horizontal directions are flat, so each tracer's interior is a
# single vertical profile. Store time, depth and size class on separate axes.

function save_profiles!(simulation, profiles)
    model = simulation.model
    i = model.clock.iteration + 1
    profiles[i, :, 1] = vec(interior(model.tracers.P_1))
    profiles[i, :, 2] = vec(interior(model.tracers.P_2))
    return nothing
end
nothing #hide

# Allocate the output on the same device as the tracers. The initial state
# is fixed for every evaluation of the predator trait.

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

# ## Differentiate the simulation
#
# Apply the parameter map inside the differentiated function so that a change
# in the predator ratio propagates through every affected palatability entry.

function active_profiles!(inputs, model, parameter_map, settings)
    runtime = model.biogeochemistry.underlying_biogeochemistry
    copyto!(runtime.parameters.p, parameter_map(inputs))
    return phytoplankton_profiles!(model, settings)
end
nothing #hide

# `ForwardWithPrimal` returns the tangent and the simulated profiles together.
# Give the single active input a unit perturbation. The model evolves during
# the simulation, so it also needs a tangent, initially zero. The map and
# time-stepping settings stay fixed.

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
    # The [BATS-like 1D column](@ref bats_column_setup) describes the
    # seasonal light and mixing used by `make_column`.

    include(pkgdir(Agate, "examples", "column_helpers.jl"))
    using .ColumnExample: make_column

    # ## Select a predator trait
    #
    # The optimum predator-to-prey diameter ratio of `Z_1` controls its feeding
    # preferences. Agate's parameter map realizes the associated palatability matrix
    # entries from this active input. The other predator's traits remain fixed.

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

    # Choose `"gpu"` on a CUDA-capable machine.

    Reactant.set_default_backend("cpu")
    model, inputs, parameter_map = prepare_column(bgc, active, grid_options)
    nothing #hide

    # ## Propagate the trait perturbation
    #
    # Reactant compiles the map, the simulation and its forward derivative together.
    # Copy both arrays back to the CPU for plotting.

    compiled_profiles = Reactant.@compile raise = true raise_first = true sync = true forward_profiles(
        model, inputs, parameter_map, settings
    )
    profiles, sensitivity = map(
        Array, compiled_profiles(model, inputs, parameter_map, settings)
    )
    nothing #hide

    # ## Phytoplankton abundance through depth and time
    #
    # Plot both concentration fields over the full year.

    using CairoMakie
    include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
    using .AgateExamplePlots: plot_tracer_depth_time

    function profile_fields(data)
        return @views (; P_1=data[:, :, 1], P_2=data[:, :, 2])
    end

    times = (0:nsteps) .* (Δt / day)
    plot_tracer_depth_time(times, grid, profile_fields(profiles))

    # ## Depth-time sensitivity fields

    # The signed, parameter-normalised sensitivity `r ∂P/∂r` has concentration
    # units. For a 1% increase in the predator ratio `r`, multiply the plotted
    # value by 0.01 to estimate the local change in biomass. Dividing by the
    # local concentration `P` would give the [elasticity](@ref parameter_elasticity)
    # wherever `P` is positive.
    #
    # Positive values indicate more biomass and negative values indicate less.
    # Each concentration panel has its own colour scale. The sensitivity panels
    # share a symmetric scale.

    sensitivities = map(field -> ratio .* field, profile_fields(sensitivity))
    plot_tracer_depth_time(
        times,
        grid,
        sensitivities;
        colormap=:balance,
        symmetric=true,
        title="Sensitivity to predator–prey size ratio",
    )
end #src
