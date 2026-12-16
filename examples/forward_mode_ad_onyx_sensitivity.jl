# # [Forward-mode AD in a SciML box model](@id forward_mode_ad_onyx_sensitivity_example)

# Where is the biomass of the first phytoplankton size class (`P_1`) most
# sensitive to its maximum growth rate? We revisit the nitrate and light
# combinations from the [SciML box model](@ref sciml_box_model_example).
# ForwardDiff.jl differentiates all 16 annual means in one forward pass.

using Agate: Onyx
using Agate.Runtime: active_parameters, ode_problem
using Agate.Introspection: tracer_indices
using ForwardDiff
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: EnsembleProblem, EnsembleThreads, successful_retcode
using Oceananigans.Units: day, hour
using CairoMakie

# ## Select the active input

# Start at the default maximum growth rate of `P_1`. Only this rate varies.
# The maximum growth rate of `P_2` stays fixed.

bgc = Onyx.construct()
idx = tracer_indices(bgc)
active = active_parameters(bgc; maximum_growth_rate=(:P_1,))
μ₀ = only(active.values)

# ## Explore niche space

# Each box has a fixed nitrate concentration and constant irradiance (PAR).
# We run for two years, allowing one year for spin-up. The second year is
# our observation window. Some sensitivities change sign in year three,
# so the results describe this particular year.

N0 = [0.01, 0.1, 0.5, 5.0]
PAR0 = [10.0, 50.0, 100.0, 200.0]
conditions = collect(Iterators.product(N0, PAR0))
nothing #hide

# Save hourly values from day 365 to day 730. The trapezoidal rule gives
# the two endpoints half weight when averaging over the 8,760 intervals.

function annual_mean(sol)
    P = sol[idx.P_1, :]
    return (sum(P) - (first(P) + last(P)) / 2) / (length(P) - 1)
end
nothing #hide

# The initial concentrations take the numeric type of `μ` so the solver can
# propagate ForwardDiff's dual numbers through both spin-up and observation.

function mean_biomass(μ)
    function problem(N, PAR)
        initial = (; N, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05)
        return ode_problem(
            bgc,
            map(typeof(μ), initial),
            730day;
            p=[μ],
            active_parameters=active,
            auxiliary=(; PAR),
            fixed_tracers=(:N,),
        )
    end

    ensemble = EnsembleProblem(
        problem(first(conditions)...);
        prob_func=(_, ctx) -> problem(conditions[ctx.sim_id]...),
    )
    solutions = solve(
        ensemble,
        Tsit5(),
        EnsembleThreads();
        trajectories=length(conditions),
        saveat=365day:hour:730day,
        save_start=false,
        abstol=1e-12,
        reltol=1e-12,
    )
    @assert all(successful_retcode, solutions.u) #hide
    return reshape(annual_mean.(solutions.u), size(conditions))
end
nothing #hide

# ## Estimate the biomass response

# Multiply the local slope by 1% of the reference rate to estimate the
# [change in biomass](@ref parameter_elasticity) in concentration units.
# This avoids dividing by biomass where `P_1` is scarce.

biomass = mean_biomass(μ₀)
sensitivity = ForwardDiff.derivative(mean_biomass, μ₀)
response = 0.01 * μ₀ * sensitivity
nothing #hide

# Check the derivative in each box against a central finite difference.
# Both perturbed ensembles start from day zero.

h = 1e-5 * μ₀
finite_difference = (mean_biomass(μ₀ + h) - mean_biomass(μ₀ - h)) / (2h)
fd_response = 0.01 * μ₀ * finite_difference
@assert all(isapprox.(response, fd_response; rtol=1e-3, atol=1e-8)) #hide
maximum(abs, response - fd_response)

# ## Compare biomass and sensitivity

fig = Figure(; size=(960, 500))
axes_options = (;
    xlabel="Fixed nitrate (mmol N m⁻³)",
    ylabel="PAR (W m⁻²)",
    xticks=(eachindex(N0), string.(N0)),
    yticks=(eachindex(PAR0), string.(PAR0)),
)
ax1 = Axis(fig[1, 1]; axes_options..., title="Mean biomass in year two")
ax2 = Axis(fig[1, 2]; axes_options..., title="Sensitivity per 1% increase in growth rate")
hm1 = heatmap!(ax1, biomass; colormap=:viridis)
hm2 = heatmap!(ax2, response; colormap=:magma)
Colorbar(fig[2, 1], hm1; vertical=false, label="P₁ biomass (mmol N m⁻³)")
Colorbar(fig[2, 2], hm2; vertical=false, label="Change in P₁ biomass (mmol N m⁻³)")

output_path = joinpath(@__DIR__, "forward_mode_ad_onyx_sensitivity.png")
save(output_path, fig)

fig

# Mean biomass peaks at 0.5 mmol N m⁻³ nitrate and 200 W m⁻² PAR.
# The largest local sensitivity occurs at higher nitrate and lower light.
# How well does the local slope predict a full 1% change in that box?

i = argmax(response)
N, PAR = conditions[i]
simulated = mean_biomass(1.01 * μ₀) - biomass
(; N, PAR, linear_estimate=response[i], simulated_change=simulated[i])

# The linear estimate overstates the change here. The central difference
# checks the slope near the default rate. A full 1% increase takes us far
# enough along the response curve for that slope to change appreciably.
