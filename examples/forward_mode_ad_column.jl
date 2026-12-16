# # [Forward-mode AD in a 1D water column](@id forward_mode_ad_column_example)
#
# A predator's preferred prey size influences the distribution of
# phytoplankton throughout the water column. Forward-mode automatic
# differentiation propagates a single trait perturbation through the ecosystem
# and returns sensitivities at every saved depth and time.
#
# We use the same Onyx ecosystem, seasonal surface irradiance, uniform
# diffusivity and hourly time steps as the
# [reverse-mode column](@ref reverse_mode_ad_column_example).
# Here the output is a pair of phytoplankton concentration fields rather than
# a scalar cumulative export objective.

using Agate
using Agate: Onyx
using Agate.Runtime: active_parameters
using CairoMakie
import Reactant
using Oceananigans
using Oceananigans.Units: day, hour

include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: plot_tracer_depth_time

# ## Select a predator trait
#
# The optimum predator-to-prey diameter ratio of `Z_1` controls its feeding
# preferences. Agate's parameter map realizes the associated palatability matrix
# entries from this active input. The other predator's traits remain fixed.

grid_options = (; size=20, z=(-200, 0), topology=(Flat, Flat, Bounded))
grid = RectilinearGrid(; grid_options...)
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
# As in the [BATS-like column](@ref 1D_column_example), surface irradiance
# follows an annual cosine cycle from 2 W m⁻² in midwinter (day 0) to 122 W m⁻²
# in midsummer (day 182.5). Here light decreases exponentially with depth
# at an attenuation coefficient of 0.05 m⁻¹.
# The model uses constant vertical diffusivity (10⁻⁴ m² s⁻¹) and sinking detritus.

include(pkgdir(Agate, "examples", "column_helpers.jl"))
using .OnyxColumn: prepare_column, forward_profiles

# Build the ecosystem on the host. Transfer its numerical model, input values
# and parameter map to Reactant. Use `"gpu"` on a CUDA-capable machine.

Reactant.set_default_backend("cpu")
model, inputs, parameter_map = prepare_column(bgc, active, grid_options)
nothing #hide

# ## Propagate the trait perturbation
#
# `forward_profiles` uses `Enzyme.autodiff` with a unit tangent for the predator
# ratio and zero initial tracer tangents. Reactant compiles the parameter map,
# the Oceananigans simulation and its hourly recording callback together.
# Both returned arrays have axes time × depth × phytoplankton class, starting
# at time zero.

compiled_profiles = Reactant.@compile raise = true raise_first = true sync = true forward_profiles(
    model, inputs, parameter_map, settings
)
profiles, sensitivity = map(
    Array, compiled_profiles(model, inputs, parameter_map, settings)
)
nothing #hide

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
# sensitivity after the initial adjustment. The derivatives include the full run.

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
