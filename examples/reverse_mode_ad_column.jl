# # [Reverse-mode AD in a 1D water column](@id reverse_mode_ad_column_example)

# Biological parameters influence particulate nitrogen export. We simulate a
# size-structured Onyx ecosystem in a 200 m Oceananigans column for one year,
# differentiate annual export at 100 m with respect to model parameters,
# and visualise the ecosystem and its sensitivities.
#
# The model has two phytoplankton and two zooplankton size classes, seasonal
# surface irradiance and mixing, and hourly time steps.

using Agate
using Agate: Onyx
using Agate.Runtime: active_parameters, parameterized
using Oceananigans
using Oceananigans.Architectures: ReactantState
using Oceananigans.Fields: interior
using Oceananigans.Units: day, hour
import Adapt, CUDA, Enzyme, Reactant

# CUDA.jl is used for kernel compilation even on the CPU.

# ## Measure export through 100 m
#
# Sinking detritus carries nitrogen downwards. Multiply its concentration in
# the cell immediately above the interface by the positive sinking speed.
# The horizontal slice contains one value in this single column.

@inline export_flux(model, settings) =
    settings.sinking_speed *
    sum(view(interior(model.tracers.D), :, :, settings.export_index))
nothing #hide

# Integrate the flux at the end of each hour. The callback also runs at
# time zero, when no time has elapsed.

function accumulate_export!(simulation, parameters)
    model = simulation.model
    (; total, settings) = parameters
    flux = export_flux(model, settings)
    total .+= ifelse(model.clock.iteration > 0, settings.Δt * flux, 0.0)
    return nothing
end
nothing #hide

# Store the running total in a one-element array on the same device as the
# detritus field. Return a scalar so one reverse pass can differentiate the
# annual export with respect to every selected input.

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

# ## Differentiate cumulative export
#
# Apply the parameter map inside the objective. A change to an allometric
# coefficient then affects every size class that uses the corresponding rate.

function active_export!(input_values, model, parameter_map, settings)
    runtime = model.biogeochemistry.underlying_biogeochemistry
    copyto!(runtime.parameters.p, parameter_map(input_values))
    return cumulative_export!(model, settings)
end
nothing #hide

# `ReverseWithPrimal` returns export and its derivatives together. The first
# argument of `active_export!` is the input vector, so `result.derivs[1]`
# contains the gradient in the same order as the selected parameters.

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
    # The [BATS-like 1D column](@ref bats_column_setup) describes the
    # seasonal light and mixing used by `make_column`.

    include(pkgdir(Agate, "examples", "column_helpers.jl"))
    using .ColumnExample: make_column

    # ## Select the active inputs

    # Maximum phytoplankton growth and zooplankton grazing rates both follow
    # a power law in cell volume, `a V^b`. The prefactor `a` scales all rates
    # together. The exponent `b` controls how they vary with size. Holding `a`
    # fixed anchors the rate at a cell volume of 1 μm³.

    grid_options = (; size=20, z=(-200, 0), topology=(Flat, Flat, Bounded))
    grid = RectilinearGrid(; grid_options...)
    sinking_speed = 2 / day
    initial_tracers = (; N=7.0, P_1=0.01, P_2=0.02, Z_1=0.03, Z_2=0.03, D=0.01) # mmol N m⁻³
    Δt = hour
    nsteps = round(Int, 365day / Δt)
    export_index = 11 # Cell immediately above 100 m.
    settings = (; Δt, nsteps, initial_tracers, sinking_speed, export_index)
    nothing #hide

    # Select both coefficients for each rate and the detritus remineralisation
    # rate. The parameter map converts these five inputs into the rates used
    # by the model.

    bgc = Onyx.construct(; grid, sinking_tracers=(; D=sinking_speed))
    active = active_parameters(
        bgc;
        maximum_growth_rate=(; prefactor=true, exponent=true),
        maximum_predation_rate=(; prefactor=true, exponent=true),
        detritus_remineralization=true,
    )
    input_values = active.values
    (; inputs=active.labels, values=input_values)

    # ## Prepare the Reactant column
    #
    # Build the ecosystem on the CPU and transfer only its numerical runtime,
    # active values and parameter map. The scientific metadata stays on the host.
    # Choose `"gpu"` on a CUDA-capable machine.

    Reactant.set_default_backend("cpu")
    reactant_grid = RectilinearGrid(ReactantState(), Float64; grid_options...)
    runtime = parameterized(
        bgc, copy(active.runtime_parameters.values); active_parameters=active
    )
    model = make_column(Reactant.to_rarray(Adapt.adapt(Array, runtime)), reactant_grid)
    inputs = Reactant.to_rarray(active.values)
    parameter_map = Reactant.to_rarray(active.parameter_map)
    nothing #hide

    # Reactant compiles the parameter map, the full simulation and its reverse
    # pass together. Transfer the resulting annual export and gradient to the CPU.

    compiled_export = Reactant.@compile raise = true raise_first = true sync = true export_gradient(
        model, inputs, parameter_map, settings
    )
    total, gradient = compiled_export(model, inputs, parameter_map, settings)
    cumulative_export = Float64(total)
    input_gradient = Array(gradient)
    (; cumulative_export)

    # Compute the [elasticity of cumulative export](@ref parameter_elasticity)
    # for each active input. The gradient follows the order of `active.labels`.
    #
    # Both exponents are negative. We report the effect of increasing their
    # magnitude by 1%, which makes the decline with size steeper. For example,
    # the growth exponent changes from −0.15 to −0.1515. The same expression
    # `(b / J) ∂J/∂b` gives the elasticity of export `J` with respect to `|b|`.

    elasticities = input_values .* input_gradient ./ cumulative_export
    (; inputs=active.labels, elasticities)

    # ## Visualise the reference ecosystem and its sensitivities

    using CairoMakie
    include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
    using .AgateExamplePlots: plot_tracer_depth_time
    nothing #hide

    # ### Phytoplankton abundance through depth and time

    # Run the ordinary CPU column with the same initial conditions to record
    # both phytoplankton profiles and the instantaneous flux for plotting.
    # The downward flux uses detritus in the cell immediately above 100 m.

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

    # ### Particulate export through 100 m

    # The instantaneous downward detritus flux is in mmol N m⁻² day⁻¹. Its time
    # integral is cumulative export, in mmol N m⁻². We start at zero and sum
    # the flux at the end of each hour, as in the differentiated simulation.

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

    # ### Sensitivity of cumulative particulate export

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
