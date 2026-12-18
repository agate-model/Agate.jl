# # [Reverse-mode AD in a 1D water column](@id reverse_mode_ad_column_example)

# In this example we will calculate annual particulate nitrogen export
# at 100 m in the [BATS-like 1D column](@ref bats_column_setup). We will
# use reverse-mode automatic differentiation (AD) to compare how five
# parameters in [Onyx](@ref Onyx) affect this annual total.

using Agate
using Agate: Onyx
using Agate.Runtime: active_parameters, parameterized
using Oceananigans
using Oceananigans.Architectures: ReactantState
using Oceananigans.Fields: interior
using Oceananigans.Units: day, hour
import Adapt, CUDA, Enzyme, Reactant

# ## Calculate annual nitrogen export

# To calculate the downward nitrogen flux at 100 m, we multiply the
# detritus concentration immediately above this depth by the sinking speed.

@inline export_flux(model, settings) =
    settings.sinking_speed *
    sum(view(interior(model.tracers.D), :, :, settings.export_index))
nothing #hide

# We multiply the flux by the length of each time step to obtain the
# amount exported during that hour.

function accumulate_export!(simulation, parameters)
    model = simulation.model
    (; total, settings) = parameters
    flux = export_flux(model, settings)
    total .+= ifelse(model.clock.iteration > 0, settings.Δt * flux, 0.0)
    return nothing
end
nothing #hide

# We use `accumulate_export!` to sum the hourly amounts over a year,
# giving annual export in mmol N m⁻².

function cumulative_export!(model, settings)
    total = similar(parent(model.tracers.D), 1)
    fill!(total, 0.0)
    set!(model; u=0.0, v=0.0, settings.initial_tracers...)
    simulation = Simulation(
        model; Δt=settings.Δt, stop_iteration=settings.nsteps, verbose=false
    )
    add_callback!(
        simulation, accumulate_export!, IterationInterval(1); parameters=(; total, settings)
    )
    run!(simulation)
    return sum(total)
end
nothing #hide

# ## Calculate the sensitivity of annual export
#
# We use Agate's `parameter_map` inside `active_export!` so that a change
# in a growth or grazing parameter affects all relevant size classes.

function active_export!(input_values, model, parameter_map, settings)
    runtime = model.biogeochemistry.underlying_biogeochemistry
    copyto!(runtime.parameters.p, parameter_map(input_values))
    return cumulative_export!(model, settings)
end
nothing #hide

# We use Enzyme.jl in reverse mode to calculate how sensitive annual
# export is to each of the five parameters in a single simulation.
# Together these sensitivities form the gradient.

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
nothing #hide

if isinteractive() || abspath(PROGRAM_FILE) == @__FILE__ #src
    # ## Set up the simulation
    #
    # We use the same seasonal light and mixing as in
    # [Onyx in a 1D column](@ref 1D_column_example).

    include(pkgdir(Agate, "examples", "column_helpers.jl"))
    using .ColumnExample: make_column

    # The 200 m column has 20 layers of 10 m each.

    # Oceananigans counts from the bottom, so layer 11 lies just above 100 m.

    grid_options = (; size=20, z=(-200, 0), topology=(Flat, Flat, Bounded))
    grid = RectilinearGrid(; grid_options...)
    sinking_speed = 2 / day
    initial_tracers = (; N=7.0, P_1=0.01, P_2=0.02, Z_1=0.03, Z_2=0.03, D=0.01) # mmol N m⁻³
    Δt = hour
    nsteps = round(Int, 365day / Δt)
    export_index = 11 # Cell immediately above 100 m.
    settings = (; Δt, nsteps, initial_tracers, sinking_speed, export_index)
    nothing #hide

    # ### Select the five parameters
    #
    # Maximum phytoplankton growth and zooplankton grazing rates each follow
    # a [power law](@ref allometric_relationships_example) `a V^b` in cell volume `V`.
    # For each process we select the prefactor `a`, which sets the overall
    # rate, and the exponent `b`, which controls how it varies with size.
    #
    # We also select the remineralisation rate to include the effect of
    # nitrogen recycling as detritus sinks.

    bgc = Onyx.construct(; grid, sinking_tracers=(; D=sinking_speed))
    active = active_parameters(
        bgc;
        maximum_growth_rate=(; prefactor=true, exponent=true),
        maximum_predation_rate=(; prefactor=true, exponent=true),
        detritus_remineralization=true,
    )
    input_values = active.values
    (; inputs=active.labels, values=input_values)

    # ### Run the column
    #
    # This CPU example requires the CUDA.jl package. No GPU is needed.

    Reactant.set_default_backend("cpu")
    reactant_grid = RectilinearGrid(ReactantState(), Float64; grid_options...)
    runtime = parameterized(
        bgc, copy(active.runtime_parameters.values); active_parameters=active
    )
    model = make_column(Reactant.to_rarray(Adapt.adapt(Array, runtime)), reactant_grid)
    inputs = Reactant.to_rarray(active.values)
    parameter_map = Reactant.to_rarray(active.parameter_map)
    nothing #hide

    # We use Reactant.jl to calculate annual export and its sensitivity
    # to each parameter at the default Onyx values.

    compiled_export = Reactant.@compile raise = true raise_first = true sync = true export_gradient(
        model, inputs, parameter_map, settings
    )
    total, gradient = compiled_export(model, inputs, parameter_map, settings)
    cumulative_export = Float64(total)
    input_gradient = Array(gradient)
    (; cumulative_export)

    # ## Compare the effects of a 1% change
    #
    # To compare parameters with different units, we calculate the
    # [elasticity of export](@ref parameter_elasticity). This estimates the
    # percentage change in annual export for a 1% increase in each
    # parameter's magnitude.
    #
    # Both exponents are negative. Increasing the magnitude of the growth
    # exponent by 1% changes it from −0.15 to −0.1515.

    elasticities = input_values .* input_gradient ./ cumulative_export
    (; inputs=active.labels, elasticities)

    # ## Plot the results

    using CairoMakie
    include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
    using .AgateExamplePlots: plot_tracer_depth_time
    nothing #hide

    # ### Phytoplankton biomass

    # To compare bloom timing with export, we repeat the simulation with
    # the default parameters and record biomass and sinking flux every hour.

    function record_reference!(simulation, data)
        model = simulation.model
        i = model.clock.iteration + 1
        data.profiles[i, :, 1] = vec(interior(model.tracers.P_1))
        data.profiles[i, :, 2] = vec(interior(model.tracers.P_2))
        data.fluxes[i] = export_flux(model, data.settings) * day
        return nothing
    end

    days = (0:nsteps) .* (Δt / day)
    profiles = zeros(nsteps + 1, grid.Nz, 2)
    fluxes = zeros(nsteps + 1)
    reference = make_column(bgc, grid)
    set!(reference; initial_tracers...)
    simulation = Simulation(reference; Δt, stop_iteration=nsteps, verbose=false)
    add_callback!(
        simulation,
        record_reference!,
        IterationInterval(1);
        parameters=(; profiles, fluxes, settings),
    )
    run!(simulation)
    plot_tracer_depth_time(days, grid, (; P_1=profiles[:, :, 1], P_2=profiles[:, :, 2]))

    # ### Nitrogen export at 100 m

    # We plot the downward flux and the cumulative amount exported since
    # the start of the year.

    cumulative = [0.0; cumsum(fluxes[2:end]) .* (Δt / day)]
    fig = Figure(; size=(900, 520))
    ax = Axis(
        fig[1, 1];
        xlabel="Time (days)",
        ylabel="mmol N m⁻² day⁻¹",
        title="Export flux at 100 m",
    )
    lines!(ax, days, fluxes)
    ax = Axis(
        fig[2, 1]; xlabel="Time (days)", ylabel="mmol N m⁻²", title="Cumulative export"
    )
    lines!(ax, days, cumulative)
    fig

    # ### Sensitivity of annual export
    #
    # We order the bars by the size of the response. Orange indicates an
    # increase in annual export and blue a decrease.

    order = sortperm(abs.(elasticities))
    values = elasticities[order]
    fig = Figure(; size=(1050, 500))
    ax = Axis(
        fig[1, 1];
        xlabel="Export change for a 1% increase in parameter magnitude (%)",
        title="Sensitivity of cumulative particulate export at 100 m",
        yticks=(1:length(values), collect(active.labels)[order]),
    )
    barplot!(ax, values; direction=:x, color=ifelse.(values .< 0, :steelblue, :darkorange))
    vlines!(ax, [0.0]; color=:gray, linestyle=:dash)
    Label(
        fig[2, 1],
        "For negative exponents, a larger magnitude means a steeper decline with size.";
        fontsize=14,
    )
    fig
end #src
