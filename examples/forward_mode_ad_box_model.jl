# # [Forward-mode AD in a SciML box model](@id forward_mode_ad_box_model_example)

# In this example we will use forward-mode automatic differentiation (AD)
# to estimate how a 1% increase in maximum phytoplankton growth rates
# affects net primary production (NPP) in [Onyx](@ref Onyx).
#
# We first calculate daily NPP in a [SciML box model](@ref sciml_box_model_example).
# We then compare mean production across 16 combinations of nitrate and light.

using Agate: Onyx
using Agate.Diagnostics: NPP, biogeochemical_diagnostics
using Agate.Runtime: active_parameters, ode_problem, realize_parameters
using ForwardDiff
using OrdinaryDiffEq: Tsit5, solve
using Oceananigans.Units: day
using CairoMakie

# ## Part 1 — Daily primary production

# Onyx calculates maximum growth rates from cell volume `V` using the
# [power law](@ref allometric_relationships_example) `a V^b`. We select
# the shared prefactor `a` to vary both rates by the same percentage.
# We denote its default value by `a₀`.

bgc = Onyx.construct()
active = active_parameters(bgc; maximum_growth_rate=(; prefactor=true,))
a₀ = only(active.values)
nothing #hide

# ### Calculate daily NPP

# We select `:P` to obtain a separate [NPP diagnostic](@ref biogeochemical_diagnostics_guide)
# for each phytoplankton size class.

rates = biogeochemical_diagnostics(bgc, NPP; tracer=:P)
keys(rates)

# We hold light (PAR) constant and allow nitrate to vary. We call
# `realize_parameters` inside `npp_problem` so ForwardDiff can follow
# the effect of `a` through both growth rates.
#
# Passing `diagnostics=rates` to `ode_problem` gives us cumulative production
# for each class.

function npp_problem(a, duration; N=7.0, PAR=100.0, fixed_tracers=())
    initial = (; N, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05)
    p = realize_parameters(active, [a])
    return ode_problem(
        bgc,
        map(typeof(a), initial),
        duration;
        p,
        active_parameters=active,
        auxiliary=(; PAR),
        diagnostics=rates,
        fixed_tracers,
    )
end
nothing #hide

# We use `diff` to subtract consecutive values of cumulative production
# one day apart. Summing across classes gives daily community NPP in
# mmol N m⁻³ d⁻¹.

options = (; abstol=1e-12, reltol=1e-12)

function daily_npp(a)
    sol = solve(npp_problem(a, 365day), Tsit5(); options..., saveat=day)
    return stack(name -> diff(sol[name, :]), keys(rates); dims=1)
end

community(npp) = sum(eachslice(npp; dims=1))
daily = daily_npp(a₀)
nothing #hide

# ### Estimate the change in production

# We use ForwardDiff.jl to calculate the sensitivity of daily NPP to `a`.
# Multiplying by 1% of `a₀` gives the [estimated change in NPP](@ref parameter_elasticity).

Δa = 0.01 * a₀
sensitivity = ForwardDiff.derivative(daily_npp, a₀)
response = Δa * community(sensitivity)
nothing #hide

# We plot daily NPP for each class, followed by the estimated daily and
# cumulative changes in community production.

days = 1:365
fig = Figure(; size=(960, 780))
time_axis = (; xticks=[0, 60, 120, 180, 240, 300, 365], limits=(0, 365, nothing, nothing))
rate_units = "mmol N m⁻³ d⁻¹"

ax = Axis(fig[1, 1]; time_axis..., title="Daily primary production", ylabel=rate_units)
lines!(ax, days, daily[1, :]; color=:teal, label="P₁")
lines!(ax, days, daily[2, :]; color=:darkorange, label="P₂")
axislegend(ax)

ax = Axis(
    fig[2, 1];
    time_axis...,
    title="Estimated daily NPP change for a 1% increase in the growth prefactor",
    ylabel=rate_units,
)
lines!(ax, days, response; color=:steelblue)

ax = Axis(
    fig[3, 1];
    time_axis...,
    title="Estimated change in cumulative community production",
    xlabel="Day",
    ylabel="mmol N m⁻³",
)
lines!(ax, days, cumsum(response); color=:steelblue)
save(joinpath(@__DIR__, "forward_mode_ad_box_model_timeseries.png"), fig) #src
fig

# ## Part 2 — Compare nitrate and light conditions

# We now hold nitrate and PAR fixed in each box and vary them between boxes.

using SciMLBase: EnsembleProblem, EnsembleThreads

N0 = [0.01, 0.1, 0.5, 5.0]
PAR0 = [10.0, 50.0, 100.0, 200.0]
conditions = collect(Iterators.product(N0, PAR0))
nothing #hide

# We run all 16 boxes as a SciML ensemble. We allow one year for each
# community to adjust, then divide production during the second year
# by 365 to obtain mean daily NPP.

function mean_npp(a)
    problem(N, PAR) = npp_problem(a, 730day; N, PAR, fixed_tracers=(:N,))
    ensemble = EnsembleProblem(
        problem(first(conditions)...);
        prob_func=(_, ctx) -> problem(conditions[ctx.sim_id]...),
    )
    solutions = solve(
        ensemble,
        Tsit5(),
        EnsembleThreads();
        options...,
        trajectories=length(conditions),
        saveat=[365day, 730day],
        save_start=false,
    )
    return stack(reshape(solutions.u, size(conditions))) do sol
        return [(sol[name, end] - sol[name, 1]) / 365 for name in keys(rates)]
    end
end
nothing #hide

# Since all boxes share the same prefactor, one call to
# `ForwardDiff.derivative` gives the sensitivity of both classes in every box.

mean_production = community(mean_npp(a₀))
class_response = Δa * ForwardDiff.derivative(mean_npp, a₀)
total_response = community(class_response)
nothing #hide

# ### Compare the two size classes

# We use the same colour scale for all three responses to show where
# changes in the two classes reinforce or offset each other.

fig = Figure(; size=(1040, 740))
axes_options = (;
    xlabel="Fixed nitrate (mmol N m⁻³)",
    ylabel="PAR (W m⁻²)",
    xticks=(eachindex(N0), string.(N0)),
    yticks=(eachindex(PAR0), string.(PAR0)),
)
limit = maximum(abs, total_response)
response_scale = (; colormap=:balance, colorrange=(-limit, limit))
ax = Axis(fig[1, 1]; axes_options..., title="Mean daily community NPP")
hm = heatmap!(ax, mean_production; colormap=:viridis)
Colorbar(fig[1, 2], hm; label=rate_units)

for (row, col, title, data) in (
    (1, 3, "Community response", total_response),
    (2, 1, "P₁ response", class_response[1, :, :]),
    (2, 3, "P₂ response", class_response[2, :, :]),
)
    axis = Axis(fig[row, col]; axes_options..., title)
    heatmap!(axis, data; response_scale...)
end
Colorbar(fig[1:2, 4]; response_scale..., label="NPP change per 1% increase ($rate_units)")
save(joinpath(@__DIR__, "forward_mode_ad_box_model_ensemble.png"), fig) #src
fig
