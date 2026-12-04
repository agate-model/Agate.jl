# # [Running a box model with SciML](@id sciml_box_model_example)

# Agate models can also be simulated as standalone ODEs with SciML. Here we
# run the default Onyx ecosystem in a well-mixed box with constant irradiance.

using Onyx
using Agate.Runtime: ode_problem
using Agate.Introspection: tracer_names
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode
using Oceananigans.Units: day
using CairoMakie

# ## Run the model

bgc = Onyx.construct()
tracers = tracer_names(bgc)
initial_conditions = (N=7.0, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05)
# Arrange the initial concentrations in the model's tracer order.
u0 = [initial_conditions[name] for name in tracers]
auxiliary = (PAR=100.0,)
tspan = (0.0, 30day)

prob = ode_problem(bgc, u0, tspan; auxiliary)
sol = solve(prob, Tsit5(); saveat=day)
@assert successful_retcode(sol) #hide
nothing #hide

fig = Figure()
ax = Axis(fig[1, 1]; xlabel="Time (days)", ylabel="Concentration (mmol N m^-3)")
for (i, name) in enumerate(tracers)
    lines!(ax, sol.t ./ day, sol[i, :]; label=string(name))
end
axislegend(ax)
fig

# ## Biogeochemical diagnostics

# Diagnostics are also supported when running models with SciML. Select the rates
# to integrate during the solve, here production and losses for phytoplankton.

using Agate.Diagnostics

rates = biogeochemical_diagnostics(bgc, (NPP, GrazingLoss, MortalityLoss); tracer=:P)
diagnostic_prob = ode_problem(bgc, u0, tspan; auxiliary, diagnostics=rates)
diagnostic_sol = solve(diagnostic_prob, Tsit5(); saveat=collect(tspan))
@assert successful_retcode(diagnostic_sol) #hide

# The cumulative diagnostics follow the tracer concentrations in the solution.
# Subtract the initial integrals from the final integrals and divide by the
# elapsed time to obtain mean rates. Onyx uses nitrogen inventory units, so the
# NPP proxy and losses below are expressed in mmol N m^-3 d^-1.

integrals = Array(diagnostic_sol)[(length(u0) + 1):end, :]
mean_rates = (integrals[:, end] - integrals[:, 1]) ./ (last(tspan) - first(tspan)) .* day
NamedTuple{keys(rates)}(Tuple(mean_rates))

# See the [diagnostics guide](@ref biogeochemical_diagnostics_guide) for available
# quantities and the [sensitivity example](@ref reverse_mode_ad_onyx_sensitivity_example)
# for differentiating SciML simulations with respect to model parameters.
