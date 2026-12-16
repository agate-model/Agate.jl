# # [Forward-mode AD in a SciML box model](@id forward_mode_ad_box_model_example)

# How does faster phytoplankton growth affect net primary production (NPP)?
# We first follow a single community through a year, then revisit the
# nitrate and light combinations in the [SciML box model](@ref sciml_box_model_example).
# ForwardDiff.jl lets us differentiate all these outputs with respect to
# one input.

using Agate: Onyx
using Agate.Diagnostics: NPP, biogeochemical_diagnostics
using Agate.Introspection: tracer_names
using Agate.Runtime: active_parameters, ode_problem, realize_parameters
using ForwardDiff
using OrdinaryDiffEq: Tsit5, solve
using Oceananigans.Units: day
using CairoMakie

# ## Part 1 — How does production change through time?

# The maximum growth rate of each phytoplankton class follows the power
# law `a V^b`, where `V` is cell volume. Increasing the shared prefactor
# `a` by 1% increases both maximum rates by 1% while keeping their ratio fixed.

bgc = Onyx.construct()
active = active_parameters(bgc; maximum_growth_rate=(; prefactor=true,))
a₀ = only(active.values)
nothing #hide

# ### Integrate primary production

# In Onyx, the [NPP diagnostic](@ref biogeochemical_diagnostics_guide) measures
# light-driven growth in nitrogen units before the products are distributed.
# It serves as a proxy for net primary production. Selecting `:P` gives one
# rate for each phytoplankton size class.

rates = biogeochemical_diagnostics(bgc, NPP; tracer=:P)
keys(rates)

# Passing `diagnostics=rates` to `ode_problem` adds one cumulative production
# integral per class after the tracers. We save just these two integrals.
# Nitrate starts at 7 mmol N m⁻³ and evolves with the community under
# constant irradiance (PAR) of 100 W m⁻².

ntracers = length(tracer_names(bgc))
npp_indices = (ntracers + 1):(ntracers + length(rates))
options = (; save_idxs=npp_indices, abstol=1e-12, reltol=1e-12)
nothing #hide

# Keep `realize_parameters` inside the function we differentiate. ForwardDiff
# then follows the prefactor through both growth rates, the evolving ecosystem
# and the NPP diagnostics. Giving the initial state the same numeric type as
# `a` allows it to carry the derivatives during the solve.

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

# Subtract consecutive values of cumulative production, saved one day
# apart, to obtain daily mean NPP in mmol N m⁻³ d⁻¹. Each row represents
# one size class. Summing the rows gives community NPP.

function daily_npp(a)
    sol = solve(npp_problem(a, 365day), Tsit5(); options..., saveat=day)
    return diff(Array(sol); dims=2)
end

community(npp) = sum(eachslice(npp; dims=1))
daily = daily_npp(a₀)
nothing #hide

# ### Differentiate the daily time series

# Scale the derivative by 1% of the default prefactor to express the
# [local response](@ref parameter_elasticity) in the same units as NPP.

Δa = 0.01 * a₀
sensitivity = ForwardDiff.derivative(daily_npp, a₀)
response = Δa * community(sensitivity)
nothing #hide

# The middle panel shows how the daily community response varies through
# the year. Summing these changes gives the cumulative response below.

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
    title="Cumulative production response",
    xlabel="Day",
    ylabel="mmol N m⁻³",
)
lines!(ax, days, cumsum(response); color=:steelblue)
save(joinpath(@__DIR__, "forward_mode_ad_box_model_timeseries.png"), fig) #src
fig

# The daily response changes sign during the first bloom. Over the whole
# year, a 1% increase in the prefactor gives an estimated 1.09% rise in NPP.

# ## Part 2 — Where is production most sensitive to growth?

# Now hold nitrate and PAR fixed in each of 16 boxes. We allow
# one year for spin-up and measure mean daily NPP in the second year.
# The derivative includes the effects of the prefactor during both years.

using SciMLBase: EnsembleProblem, EnsembleThreads

N0 = [0.01, 0.1, 0.5, 5.0]
PAR0 = [10.0, 50.0, 100.0, 200.0]
conditions = collect(Iterators.product(N0, PAR0))
nothing #hide

# We need only the cumulative production at days 365 and 730. Subtract
# the first year's total and divide by the 365 days in year two. Stacking
# the results gives an array indexed by size class, nitrate and PAR.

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
        return (last(sol.u) - first(sol.u)) / 365
    end
end
nothing #hide

# One forward pass computes the sensitivities for both size classes in
# every box. Their sum gives the community response.

mean_production = community(mean_npp(a₀))
class_response = Δa * ForwardDiff.derivative(mean_npp, a₀)
total_response = community(class_response)
nothing #hide

# ### Compare community and size-class responses

# The three response panels share a colour scale. Blue indicates a predicted
# decrease in production and red an increase for a 1% rise in the prefactor.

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

# Community NPP is most sensitive at 5 mmol N m⁻³ nitrate and 50 W m⁻² PAR.
# At the same nitrate concentration under dimmer light (10 W m⁻²), the
# two size classes respond in opposite directions. Production by `P_1`
# decreases, but the larger increase in `P_2` raises community NPP.
