# # [Process diagnostics](@id process_diagnostics_example)

# A standing stock can be similar in two models even when their turnover differs.
# Agate generates process-resolved gross rates and routed tracer tendencies from
# the same compiled expressions that drive the model. Here we diagnose a short
# Onyx box-model trajectory, including the growth rate of rare phytoplankton.

using Agate
using Onyx
using Agate.Diagnostics: diagnostic_catalogue, process_diagnostics, diagnostic_trajectory
using Agate.Runtime: ode_problem
using OrdinaryDiffEq: Tsit5, solve
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Units: day

bgc = Onyx.construct()
state = (N=7.0, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05)
auxiliary = (PAR=100.0,)

# ## Discover and select processes

catalogue = diagnostic_catalogue(bgc)

# Find a growth rate for P_1 from its realized participant identity. The process
# name comes from the model definition, rather than a provider-specific diagnostic list.

growth_entry = first(
    filter(catalogue) do entry
        return :plankton in entry.specific_roles && entry.participants.plankton === :P_1
    end,
)
selection = (process=growth_entry.process, participants=(plankton=:P_1,))
gross_growth = process_diagnostics(bgc; selection...)
specific_growth = process_diagnostics(bgc; selection..., quantity=:specific_rate)
keys(specific_growth)

# At positive biomass, the specific rate equals the gross rate divided by biomass.
# At zero biomass, it evaluates the actual growth factor without that division.

@assert only(specific_growth(state; auxiliary)) ≈
    only(gross_growth(state; auxiliary)) / state.P_1
absent = merge(state, (P_1=0.0,))
@assert only(gross_growth(absent; auxiliary)) == 0
@assert only(specific_growth(absent; auxiliary)) ≈ only(specific_growth(state; auxiliary))
only(specific_growth(absent; auxiliary)) * day

# ## Diagnose a saved trajectory

tracers = required_biogeochemical_tracers(bgc)
u0 = [state[name] for name in tracers]
problem = ode_problem(bgc, u0, (0.0, 3day); auxiliary)
solution = solve(problem, Tsit5(); saveat=day / 4, abstol=1e-9, reltol=1e-9)
production = diagnostic_trajectory(gross_growth, solution; auxiliary)
specific = diagnostic_trajectory(specific_growth, solution; auxiliary)
p1_index = findfirst(==(:P_1), tracers)

# Check the two diagnostic definitions throughout the trajectory, not just at the
# initial state. Ordinary integration uses the usual compiled tendency path.
for (u, gross, rate) in zip(solution.u, production.values, specific.values)
    @assert only(gross) ≈ only(rate) * u[p1_index]
end

# Report a time-weighted mean specific growth rate in d⁻¹ over the final day.
# The quadrature uses the chosen sampling interval and can be refined independently.
final_day = diagnostic_trajectory(
    specific_growth, solution; times=range(2day, 3day; length=25), auxiliary
)
rates = only.(final_day.values)
mean_rate = sum(diff(final_day.times) .* (rates[1:(end - 1)] .+ rates[2:end]) ./ 2) / day
mean_rate * day

# ## Separate the contributions to a tracer

# Unlike gross fluxes, tendencies carry the sign and any product or elemental
# conversion weights. Sum the contributions to reconstruct the biological tendency.
p1_contributions = process_diagnostics(bgc; quantity=:tendency, tracer=:P_1)
u = last(solution.u)
t = last(solution.t)
contributions = p1_contributions(u; auxiliary, t)
@assert sum(contributions) ≈ bgc(Val(:P_1), 0, 0, 0, t, u..., auxiliary.PAR)
collect(zip(keys(p1_contributions), contributions))
