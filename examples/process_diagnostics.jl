# # [Process diagnostics](@id process_diagnostics_example)

# Agate exposes gross process rates, routed tracer tendencies and analytic specific
# rates using the same compiled expressions that drive model integration.

using Onyx
using Agate.Diagnostics: diagnostic_catalogue, process_diagnostics, diagnostic_trajectory
using Agate.Runtime: ode_problem
using OrdinaryDiffEq: Tsit5, solve
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Units: day

bgc = Onyx.construct()
state = (N=7.0, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05)
auxiliary = (PAR=100.0,)

# Select P_1 growth using its catalogue entry.

catalogue = diagnostic_catalogue(bgc)
entry = first(
    filter(catalogue) do item
        return :plankton in item.specific_roles && item.participants.plankton === :P_1
    end,
)
selection = (process=entry.process, participants=(plankton=:P_1,))
gross = process_diagnostics(bgc; selection...)
specific = process_diagnostics(bgc; selection..., normalization=:plankton)
keys(specific)

# At zero biomass, gross production vanishes but the specific growth factor remains.

absent = merge(state, (P_1=0.0,))
@assert only(gross(absent; auxiliary)) == 0
@assert only(specific(absent; auxiliary)) ≈ only(gross(state; auxiliary)) / state.P_1

# Evaluate a saved trajectory and average specific growth over the final day (d⁻¹).

tracers = required_biogeochemical_tracers(bgc)
u0 = [state[name] for name in tracers]
solution = solve(
    ode_problem(bgc, u0, (0.0, 3day); auxiliary),
    Tsit5();
    saveat=day / 4,
    abstol=1e-9,
    reltol=1e-9,
)
production = diagnostic_trajectory(gross, solution; auxiliary)
specific_growth = diagnostic_trajectory(specific, solution; auxiliary)
p1 = findfirst(==(:P_1), tracers)
for (u, flux, rate) in zip(solution.u, production.values, specific_growth.values)
    @assert only(flux) ≈ only(rate) * u[p1]
end
final_day = diagnostic_trajectory(
    specific, solution; times=range(2day, 3day; length=25), auxiliary
)
rates = only.(final_day.values)
mean_rate = sum(diff(final_day.times) .* (rates[1:(end - 1)] .+ rates[2:end]) ./ 2) / day
mean_rate * day

# Signed process contributions sum to the P_1 biological tendency.

contributions = process_diagnostics(bgc; quantity=:tendency, tracer=:P_1)
u, t = last(solution.u), last(solution.t)
contribution_values = contributions(u; auxiliary, t)
@assert sum(contribution_values) ≈ bgc(Val(:P_1), 0, 0, 0, t, u..., auxiliary.PAR)
collect(zip(keys(contributions), contribution_values))
