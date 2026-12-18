# # [Forward-mode AD in a SciML box model](@id forward_mode_ad_box_model_example)

# In this example we explore how faster phytoplankton growth affects net
# primary production (NPP). We first run Onyx for one year in a
# [SciML box model](@ref sciml_box_model_example) under constant light.
# Nitrate changes as the community grows and recycles nutrients. We use
# ForwardDiff.jl to estimate how a 1% increase in maximum growth rates
# would change daily production.
#
# We then run the same ecosystem in 16 boxes with different fixed nitrate
# concentrations and light levels to find where production is most sensitive
# to growth.

using Agate: Onyx
using Agate.Diagnostics: NPP, biogeochemical_diagnostics
using Agate.Runtime: active_parameters, ode_problem, realize_parameters
using ForwardDiff
using OrdinaryDiffEq: Tsit5, solve
using Oceananigans.Units: day
using CairoMakie

# ## Part 1 — How does production change through time?

# In the default Onyx ecosystem, the maximum growth rate of each
# phytoplankton size class follows the power law `a V^b`, where `V` is
# cell volume. We select the shared prefactor `a` because increasing it
# by 1% raises both maximum growth rates by 1% while keeping their ratio fixed.

bgc = Onyx.construct()
active = active_parameters(bgc; maximum_growth_rate=(; prefactor=true,))
a₀ = only(active.values)
nothing #hide

# ### Integrate primary production

# In Onyx, the [NPP diagnostic](@ref biogeochemical_diagnostics_guide) measures
# light-driven growth in nitrogen units before the products are distributed.
# Selecting `:P` gives one rate for each phytoplankton size class.

rates = biogeochemical_diagnostics(bgc, NPP; tracer=:P)
keys(rates)

# We start with 7 mmol N m⁻³ of nitrate and hold photosynthetically active
# radiation (PAR) at 100 W m⁻². Passing `diagnostics=rates` to `ode_problem`
# tells the solver to accumulate production for each class over time.
#
# `realize_parameters` converts `a` into the two maximum growth rates.
# We keep this calculation inside `npp_problem` so ForwardDiff can follow
# the effect of `a` through both rates and into production.
# Giving the initial concentrations the same numeric type as `a` lets the
# solver carry their derivatives as the community evolves.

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

# We save the solution once a day. For example, `sol[:NPP_P_1, :]` gives
# cumulative production by the smaller class at every saved time. Subtracting
# consecutive values gives daily mean NPP in mmol N m⁻³ d⁻¹. We stack the
# two time series as rows and sum them to obtain community NPP.

options = (; abstol=1e-12, reltol=1e-12)

function daily_npp(a)
    sol = solve(npp_problem(a, 365day), Tsit5(); options..., saveat=day)
    return stack(name -> diff(sol[name, :]), keys(rates); dims=1)
end

community(npp) = sum(eachslice(npp; dims=1))
daily = daily_npp(a₀)
nothing #hide

# ### Differentiate the daily time series

# ForwardDiff computes the derivative of each day's production with respect
# to `a` at its default value `a₀`. We multiply by `Δa = 0.01 * a₀` to estimate
# the [change in daily NPP](@ref parameter_elasticity) for a 1% increase in `a`.

Δa = 0.01 * a₀
sensitivity = ForwardDiff.derivative(daily_npp, a₀)
response = Δa * community(sensitivity)
nothing #hide

# We use [CairoMakie](https://docs.makie.org/stable/) to plot daily NPP
# for each size class (top) and the estimated change in daily community
# NPP (middle). The bottom panel adds up those daily changes from day one.
# Its value on day 365 is the estimated change in total community
# production over the year, in mmol N m⁻³.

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

# ## Part 2 — Where is production most sensitive to growth?

# To compare nutrient and light conditions, we hold nitrate and PAR fixed
# in each box. We pair four nitrate concentrations (0.01–5 mmol N m⁻³)
# with four light levels (10–200 W m⁻²). Each community has one year to
# adjust to its environment before we measure mean daily NPP in year two.

using SciMLBase: EnsembleProblem, EnsembleThreads

N0 = [0.01, 0.1, 0.5, 5.0]
PAR0 = [10.0, 50.0, 100.0, 200.0]
conditions = collect(Iterators.product(N0, PAR0))
nothing #hide

# We run the 16 boxes as a SciML ensemble. For each class we subtract
# cumulative production at day 365 from the total at day 730 and divide
# by 365 days. Only production in year two counts towards the mean,
# but growth during spin-up still shapes the community that enters
# year two. We stack the results by size class, nitrate and PAR.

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

# Every box uses the same prefactor `a`. Since we vary just one input,
# ForwardDiff can track its effect on both classes in all 16 boxes in
# one run of the ensemble. We sum the two class responses in each box
# to find the change in mean daily community NPP.

mean_production = community(mean_npp(a₀))
class_response = Δa * ForwardDiff.derivative(mean_npp, a₀)
total_response = community(class_response)
nothing #hide

# ### Compare community and size-class responses

# The first panel shows mean daily community NPP at the default prefactor.
# The other three panels share a colour scale so we can see where the two
# classes reinforce or offset each other. Blue indicates a decrease in NPP
# and red an increase for a 1% rise in the prefactor.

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
