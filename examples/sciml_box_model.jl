# # [Onyx in a SciML box model](@id sciml_box_model_example)

# Agate models can be simulated as standalone ODEs using
# [OrdinaryDiffEq.jl](https://docs.sciml.ai/OrdinaryDiffEq/stable/),
# part of the [SciML ecosystem](https://sciml.ai/).
# Here we run the default Onyx ecosystem in a well-mixed box.

using Agate: Onyx
using Agate.Runtime: ode_problem
using Agate.Introspection: tracer_names, tracer_indices
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode
using Oceananigans.Units: day
using CairoMakie

# ## Run the model

bgc = Onyx.construct()
tracers = tracer_names(bgc)
initial_conditions = (N=7.0, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05) #hide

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

# ## Explore niche space

# SciML's [ensemble interface](https://docs.sciml.ai/SciMLBase/stable/interfaces/Ensembles/)
# allows us to explore ecosystem responses across a grid of environmental conditions. Here we run a 4 × 4
# grid search across fixed nitrate and constant irradiance (PAR).

using SciMLBase: EnsembleProblem, EnsembleThreads

N0 = [0.01, 0.1, 0.5, 5.0]
PAR0 = [10.0, 50.0, 100.0, 200.0]

conditions = collect(Iterators.product(N0, PAR0))

ensemble = EnsembleProblem(
    fixed_prob;
    prob_func=(_, ctx) -> begin
        N, PAR = conditions[ctx.sim_id]

        ode_problem(
            bgc,
            merge(initial_conditions, (N=N,)),
            t_end;
            auxiliary=(PAR=PAR,),
            fixed_tracers=(:N,),
        )
    end,
)

ensemble_sol = solve(
    ensemble, Tsit5(), EnsembleThreads(); trajectories=length(conditions), saveat=t_end
)
@assert all(successful_retcode, ensemble_sol.u) #hide
@assert [s.u[end][idx.N] for s in ensemble_sol.u] == vec(first.(conditions)) #hide

# Plot final P_1 biomass across the sampled nitrate and PAR combinations.

P_final = reshape([s.u[end][idx.P_1] for s in ensemble_sol.u], size(conditions))

fig = Figure()
ax = Axis(
    fig[1, 1];
    xlabel="Fixed nitrate (mmol N m^-3)",
    ylabel="PAR",
    xticks=(eachindex(N0), string.(N0)),
    yticks=(eachindex(PAR0), string.(PAR0)),
)
hm = heatmap!(ax, P_final)
Colorbar(fig[1, 2], hm; label="Final P_1 (mmol N m^-3)")
fig

# ## Biogeochemical diagnostics

# In addition to tracer concentrations, we can quantify the biological
# processes driving ecosystem dynamics. Here we evaluate phytoplankton
# production and losses at the saved states of the first box simulation.

using Agate.Diagnostics

rates = biogeochemical_diagnostics(bgc, (NPP, GrazingLoss, MortalityLoss); tracer=:P)
samples = [rates(bgc, u; auxiliary, t) for (u, t) in zip(sol.u, sol.t)]
@assert all(d -> all(isfinite, values(d)), samples) #hide

# Onyx represents nitrogen, so the NPP proxy and losses are expressed in
# mmol N m^-3 d^-1 after converting the rates from seconds to days.

fig = Figure()
ax = Axis(fig[1, 1]; xlabel="Time (days)", ylabel="Rate (mmol N m^-3 d^-1)")
for name in keys(rates)
    lines!(ax, sol.t ./ day, [d[name] * day for d in samples]; label=string(name))
end
axislegend(ax)
fig

# See the [diagnostics guide](@ref biogeochemical_diagnostics_guide) for available
# quantities and the [forward-mode AD example](@ref forward_mode_ad_onyx_sensitivity_example)
# for differentiating SciML simulations with respect to model parameters.
