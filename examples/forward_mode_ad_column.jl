# # [Forward-mode AD in a 1D water column](@id forward_mode_ad_column_example)
#
# A predator's preferred prey size influences the distribution of
# phytoplankton throughout the water column. Forward-mode automatic
# differentiation propagates a single trait perturbation through the ecosystem
# and returns sensitivities at every saved depth and time.
#
# We use the same Onyx ecosystem, constant surface irradiance, uniform
# diffusivity and hourly time steps as the
# [reverse-mode column](@ref reverse_mode_ad_column_example).
# Here the output is a pair of phytoplankton concentration fields rather than
# a scalar cumulative export objective.

using Agate
using Agate: Onyx
using Agate.Runtime: active_parameters, realize_parameters
using CairoMakie
using Enzyme
using Oceananigans
using Oceananigans.Units: day, hour

include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: plot_tracer_depth_time

# ## Select a predator trait
#
# The optimum predator-to-prey diameter ratio of `Z_1` controls its feeding
# preferences. Agate's parameter map realizes the associated palatability matrix
# entries from this active input. The other predator's traits remain fixed.

grid = RectilinearGrid(; size=20, z=(-200, 0), topology=(Flat, Flat, Bounded))
sinking_speed = 2 / day
Δt = hour
nsteps = round(Int, 365day / Δt)
spinup_steps = round(Int, 120day / Δt)
settings = (; Δt, nsteps)

bgc = Onyx.construct(; grid, sinking_tracers=(; D=sinking_speed))
active = active_parameters(bgc; optimum_predator_prey_ratio=(:Z_1,))
ratio = only(active.values)
nothing #hide

# ## Configure the column
#
# Surface irradiance is fixed at 70 W m⁻² and decreases exponentially with
# depth, with an attenuation coefficient of 0.05 m⁻¹. The model uses constant
# vertical diffusivity (10⁻⁴ m² s⁻¹) and sinking detritus.

include(pkgdir(Agate, "examples", "column_helpers.jl"))
using .OnyxColumn: make_column, simulate_profiles!, profiles_at_ratio

# The parameter map turns one predator ratio into several palatability entries.
# Initialise the column with these values. The arrays below store time × depth
# × phytoplankton class, starting at time zero.

runtime_values = realize_parameters(active, active.values)
runtime = Agate.Runtime.parameterized(bgc, runtime_values; active_parameters=active)
model = make_column(runtime, grid)
profiles = zeros(nsteps + 1, grid.Nz, 2)
sensitivity = zero(profiles)
nothing #hide

# ## Propagate the trait perturbation
#
# At the start of each simulation, `simulate_profiles!` evaluates
# `parameter_map(input_values)` and copies the result into the model. It then
# records both phytoplankton profiles every hour. One call to Enzyme
# differentiates the map and the entire trajectory together.
#
# Each `Duplicated` pairs a value with its tangent. A unit tangent for the ratio
# gives the derivative with respect to that ratio. The initial concentrations
# are fixed, so their tangents start at zero.

Enzyme.autodiff(
    Enzyme.set_runtime_activity(Enzyme.Forward),
    simulate_profiles!,
    Enzyme.Const, # No active return value.
    Enzyme.Duplicated(profiles, sensitivity), # Concentrations and their derivatives.
    Enzyme.Duplicated(active.values, [1.0]), # Differentiate with respect to the ratio.
    Enzyme.Duplicated(model, Enzyme.make_zero(model)), # Model with zero initial tangent.
    Enzyme.Const(active.parameter_map), # Fixed mapping from active inputs to runtime parameters.
    Enzyme.Const(settings), # Fixed simulation settings.
)
nothing #hide

# ## Check against independently constructed ecosystems
#
# Rebuild ordinary Onyx models with the predator trait changed by a small
# amount in either direction. Compare the ordinary trajectory and the central
# finite difference with the concentrations and sensitivities returned by AD.
# Check each class separately and report its largest absolute derivative error.

function check_profiles(profiles, sensitivity, ratio, grid, sinking_speed, settings)
    at_ratio(r) = profiles_at_ratio(r, grid, sinking_speed, settings)
    @assert isapprox(profiles, at_ratio(ratio); rtol=1e-8, atol=1e-10)

    h = 5e-5 * ratio
    plus, minus = at_ratio(ratio + h), at_ratio(ratio - h)
    return map(axes(sensitivity, 3)) do k
        ad = view(sensitivity, :, :, k)
        fd = @views (plus[:, :, k] .- minus[:, :, k]) ./ (2h)
        @assert isapprox(ad, fd; rtol=1e-3, atol=1e-9)
        return maximum(abs(a - b) for (a, b) in zip(ad, fd))
    end
end

errors = check_profiles(profiles, sensitivity, ratio, grid, sinking_speed, settings)
(; P_1=errors[1], P_2=errors[2])

# ## Phytoplankton abundance through depth and time
#
# First plot both concentration fields over the full simulation, including
# the initial adjustment.

function profile_fields(data, rows)
    return @views (; P_1=data[rows, :, 1], P_2=data[rows, :, 2])
end

times = (0:nsteps) .* (Δt / day)
concentrations = profile_fields(profiles, :)
plot_tracer_depth_time(times, grid, concentrations)

# ## Depth-time sensitivity fields after initial adjustment
#
# Focus on days 120–365 to examine the biomass distribution and its
# sensitivity after the initial adjustment. Both the differentiated
# trajectory and the finite-difference comparisons cover the full run.

analysis = (spinup_steps + 1):length(times)
postspinup = profile_fields(profiles, analysis)
plot_tracer_depth_time(times[analysis], grid, postspinup)

# The signed, parameter-normalised sensitivity `r ∂P/∂r` has concentration
# units and describes the local biomass change per unit fractional change
# in the predator ratio. For a small 1% increase in `r`, multiply the
# plotted sensitivity by 0.01. Positive values indicate more biomass and
# negative values indicate less. Each concentration panel has its own
# colour scale; the sensitivity panels share a symmetric scale.

sensitivities = map(field -> ratio .* field, profile_fields(sensitivity, analysis))
plot_tracer_depth_time(
    times[analysis],
    grid,
    sensitivities;
    colormap=:balance,
    symmetric=true,
    title="Sensitivity to predator–prey size ratio",
)
