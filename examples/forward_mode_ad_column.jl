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
using OceanBioME: Biogeochemistry, PrescribedPhotosyntheticallyActiveRadiation
using Oceananigans
using Oceananigans.Fields: FunctionField
using Oceananigans.Units: day, hour

include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: plot_tracer_depth_time

# ## Select a predator trait
#
# The optimum predator-to-prey diameter ratio of `Z_1` controls its feeding
# preferences. Agate's trait map realizes the associated palatability matrix
# entries from this scientific input. The other predator's traits remain fixed.

grid = RectilinearGrid(; size=(1, 1, 20), extent=(20, 20, 200))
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

@inline column_PAR(x, y, z, t) = 70.0 * exp(0.05z)

function make_column(bgc, grid)
    clock = Clock(; time=zero(grid))
    PAR = FunctionField{Center,Center,Center}(column_PAR, grid; clock)
    biology = Biogeochemistry(
        bgc; light_attenuation=PrescribedPhotosyntheticallyActiveRadiation(PAR)
    )
    model = HydrostaticFreeSurfaceModel(
        grid;
        clock,
        biogeochemistry=biology,
        closure=ScalarDiffusivity(; ν=1e-4, κ=1e-4),
        free_surface=Oceananigans.Models.ExplicitFreeSurface(),
    )
    set!(model; N=7.0, P_1=0.01, P_2=0.02, Z_1=0.03, Z_2=0.03, D=0.01)
    return model
end
nothing #hide

# Record both phytoplankton size classes at every time step, including the
# initial state.

function record_profiles!(profiles, model, settings)
    (; Δt, nsteps) = settings
    for i in 1:(nsteps + 1)
        for k in 1:model.grid.Nz
            profiles[i, k, 1] = model.tracers.P_1[1, 1, k]
            profiles[i, k, 2] = model.tracers.P_2[1, 1, k]
        end
        i <= nsteps && time_step!(model, Δt)
    end
    return nothing
end
nothing #hide

# ## Propagate the trait perturbation
#
# Define the simulation as a function of the selected scientific inputs. The
# parameter map converts the predator ratio to the realised runtime parameters,
# and the simulation records both phytoplankton concentration fields. Enzyme
# differentiates these operations together using the chain rule.

function simulate!(profiles, input_values, model, parameter_map, settings)
    runtime = model.biogeochemistry.underlying_biogeochemistry
    copyto!(runtime.parameters.p, parameter_map(input_values))
    record_profiles!(profiles, model, settings)
    return nothing
end

runtime_values = realize_parameters(active, active.values)
runtime = Agate.Runtime.parameterized(
    bgc, runtime_values; active_parameters=active.runtime_parameters
)
model = make_column(runtime, grid)
profiles = zeros(nsteps + 1, grid.Nz, 2)
sensitivity = zero(profiles)
nothing #hide

# Forward mode propagates a value and its derivative (tangent) together.
# Seeding the selected ratio with one computes the derivative with respect
# to that ratio. The evolving model starts with zero sensitivity because the
# initial concentrations are fixed.

Enzyme.autodiff(
    Enzyme.set_runtime_activity(Enzyme.Forward),
    simulate!,
    Enzyme.Const, # No active return value.
    Enzyme.Duplicated(profiles, sensitivity), # Concentrations and their derivatives.
    Enzyme.Duplicated(active.values, [1.0]), # Differentiate with respect to the ratio.
    Enzyme.Duplicated(model, Enzyme.make_zero(model)), # Model with zero initial tangent.
    Enzyme.Const(active.parameter_map), # Fixed mapping from scientific inputs to runtime parameters.
    Enzyme.Const(settings), # Fixed simulation settings.
)
nothing #hide

# ## Check against independently constructed ecosystems
#
# Rebuild ordinary Onyx models with the predator trait changed by a small
# amount in either direction. Compare the ordinary trajectory and the central
# finite difference with the concentrations and sensitivities returned by AD.

function profiles_at_ratio(ratio, grid, sinking_speed, settings)
    bgc = Onyx.construct(;
        grid,
        sinking_tracers=(; D=sinking_speed),
        parameters=(; optimum_predator_prey_ratio=(; Z_1=ratio)),
    )
    profiles = zeros(settings.nsteps + 1, grid.Nz, 2)
    record_profiles!(profiles, make_column(bgc, grid), settings)
    return profiles
end

reference = profiles_at_ratio(ratio, grid, sinking_speed, settings)
@assert isapprox(profiles, reference; rtol=1e-8, atol=1e-10)

h = 5e-5 * ratio
plus = profiles_at_ratio(ratio + h, grid, sinking_speed, settings)
minus = profiles_at_ratio(ratio - h, grid, sinking_speed, settings)
finite_differences = (plus .- minus) ./ (2h)
for k in axes(sensitivity, 3)
    @assert isapprox(
        view(sensitivity, :, :, k), view(finite_differences, :, :, k); rtol=1e-3, atol=1e-9
    )
end
(; maximum_absolute_error=maximum(abs, sensitivity .- finite_differences))

# ## Phytoplankton abundance through depth and time
#
# First plot both concentration fields over the full simulation, including
# the initial adjustment.

times = (0:nsteps) .* (Δt / day)
concentrations = (; P_1=profiles[:, :, 1], P_2=profiles[:, :, 2])
plot_tracer_depth_time(times, grid, concentrations)

# ## Depth-time sensitivity fields after initial adjustment
#
# Focus on days 120–365 to examine the biomass distribution and its
# sensitivity after the initial adjustment. Both the differentiated
# trajectory and the finite-difference comparisons cover the full run.

analysis = (spinup_steps + 1):length(times)
postspinup = (; P_1=profiles[analysis, :, 1], P_2=profiles[analysis, :, 2])
plot_tracer_depth_time(times[analysis], grid, postspinup)

# The signed, parameter-normalised sensitivity `r ∂P/∂r` has concentration
# units and describes the local biomass change per unit fractional change
# in the predator ratio. For a small 1% increase in `r`, multiply the
# plotted sensitivity by 0.01. Positive values indicate more biomass and
# negative values indicate less. Each concentration panel has its own
# colour scale; the sensitivity panels share a symmetric scale.

sensitivities = (;
    P_1=ratio .* sensitivity[analysis, :, 1], P_2=ratio .* sensitivity[analysis, :, 2]
)
plot_tracer_depth_time(
    times[analysis],
    grid,
    sensitivities;
    colormap=:balance,
    symmetric=true,
    title="Sensitivity to predator–prey size ratio",
)
