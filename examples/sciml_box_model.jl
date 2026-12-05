# # [Running a box model with SciML](@id sciml_box_model_example)

# Agate models can also be simulated as standalone ODEs with SciML. Here we
# run the default Onyx ecosystem in a well-mixed box with constant irradiance.

using Onyx
using Agate.Runtime: ode_problem
using Agate.Introspection: tracer_names, tracer_indices
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode
using Oceananigans.Units: day
using CairoMakie

# ## Run the model

bgc = Onyx.construct()
tracers = tracer_names(bgc)
initial_conditions = (N=7.0, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05)

# Agate arranges the named initial concentrations in the model's tracer order.

auxiliary = (PAR=100.0,)
t_end = 30day

prob = ode_problem(bgc, initial_conditions, t_end; auxiliary)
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

# ## Run the model with a fixed tracer

# Any tracer can be held at its initial concentration using `fixed_tracers`.
# Here we prescribe nitrate, with a compensating external flux balancing
# its net biological tendency.

idx = tracer_indices(bgc)
fixed_prob = ode_problem(bgc, initial_conditions, t_end; auxiliary, fixed_tracers=(:N,))
fixed_sol = solve(fixed_prob, Tsit5(); saveat=day)
@assert successful_retcode(fixed_sol) #hide
@assert all(==(initial_conditions.N), fixed_sol[idx.N, :]) #hide
nothing #hide

fig = Figure()
ax = Axis(fig[1, 1]; xlabel="Time (days)", ylabel="Concentration (mmol N m^-3)")
for (i, name) in enumerate(tracers)
    lines!(ax, fixed_sol.t ./ day, fixed_sol[i, :]; label=string(name))
end
axislegend(ax)
fig

# ## Explore a grid of fixed nitrate concentrations

# SciML's ensemble interface allows us to explore how the ecosystem responds
# to different prescribed tracer concentrations. Here we run 16 independent
# boxes spanning nutrient-depleted to nutrient-replete conditions.

using SciMLBase: EnsembleProblem, EnsembleThreads, remake

N0 = [
    0.00  0.01  0.02   0.05
    0.10  0.15  0.20   0.25
    0.30  0.40  0.50   0.75
    1.00  2.00  5.00  10.00
]

ensemble = EnsembleProblem(fixed_prob; prob_func=(p, ctx) -> begin
    u0 = copy(p.u0)
    u0[idx.N] = N0[ctx.sim_id]
    remake(p; u0)
end)

ensemble_sol = solve(
    ensemble, Tsit5(), EnsembleThreads(); trajectories=length(N0), saveat=t_end
)
@assert all(successful_retcode, ensemble_sol.u) #hide
@assert all(i -> ensemble_sol.u[i].u[end][idx.N] == N0[i], eachindex(ensemble_sol.u)) #hide

P_final = reshape([s.u[end][idx.P_1] for s in ensemble_sol.u], size(N0))

fig = Figure()
ax = Axis(fig[1, 1]; xlabel="Grid x", ylabel="Grid y")
hm = heatmap!(ax, P_final)
Colorbar(fig[1, 2], hm; label="Final P_1 (mmol N m^-3)")
fig

# ## Biogeochemical diagnostics

# In addition to tracer concentrations, we can quantify the biological
# processes driving ecosystem dynamics. Here we integrate phytoplankton
# production and losses during the simulation.

using Agate.Diagnostics

rates = biogeochemical_diagnostics(bgc, (NPP, GrazingLoss, MortalityLoss); tracer=:P)
diagnostic_prob = ode_problem(bgc, initial_conditions, t_end; auxiliary, diagnostics=rates)
diagnostic_sol = solve(diagnostic_prob, Tsit5(); saveat=collect(diagnostic_prob.tspan))
@assert successful_retcode(diagnostic_sol) #hide

# The cumulative diagnostics follow the tracer concentrations in the solution.
# Subtract the initial integrals from the final integrals and divide by the
# elapsed time to obtain mean rates. Onyx uses nitrogen inventory units, so the
# NPP proxy and losses below are expressed in mmol N m^-3 d^-1.

integrals = Array(diagnostic_sol)[(length(tracers) + 1):end, :]
mean_rates = (integrals[:, end] - integrals[:, 1]) ./ t_end .* day
NamedTuple{keys(rates)}(Tuple(mean_rates))

# See the [diagnostics guide](@ref biogeochemical_diagnostics_guide) for available
# quantities and the [sensitivity example](@ref reverse_mode_ad_onyx_sensitivity_example)
# for differentiating SciML simulations with respect to model parameters.