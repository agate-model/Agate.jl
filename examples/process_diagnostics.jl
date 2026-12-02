# # [Process diagnostics](@id process_diagnostics_example)

# Run Onyx and diagnose biological rates along the resulting trajectory.

using Onyx
using Agate.Diagnostics: process_diagnostics
using Agate.Processes: Growth, Grazing, Mortality
using Agate.Runtime: ode_problem
using OrdinaryDiffEq: Tsit5, solve
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Units: day

bgc = Onyx.construct()
state = (N=7.0, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05)
auxiliary = (PAR=100.0,)
tracers = required_biogeochemical_tracers(bgc)
u0 = [state[name] for name in tracers]
solution = solve(ode_problem(bgc, u0, (0.0, 3day); auxiliary), Tsit5(); saveat=day / 4)

# Gross growth rates (one per phytoplankton class) and total production per day.

production = process_diagnostics(bgc, solution; process=Growth, auxiliary)
total_production = sum.(production.values) .* day

# Signed contributions to phytoplankton biomass. Select a group or a single class.

retained = process_diagnostics(bgc, solution; process=Growth, tracer=:P, auxiliary)
grazing = process_diagnostics(bgc, solution; process=Grazing, tracer=:P, auxiliary)
mortality = process_diagnostics(bgc, solution; process=Mortality, tracer=:P, auxiliary)
budget = process_diagnostics(bgc, solution; tracer=:P_1, auxiliary)
collect(zip(budget.keys, last(budget.values)))

# A specific growth rate is defined even at zero biomass. Reuse a local evaluator
# for calibration or instantaneous analysis; its equations are identical to those
# used in the trajectory diagnostics.

specific = process_diagnostics(bgc; process=Growth, tracer=:P_1, normalization=:plankton)
absent = merge(state, (P_1=0.0,))
sum(specific(absent; auxiliary)) * day

# Evaluate the specific retained growth of P_1 over the final day and compute
# its time-weighted mean (d^-1).

final_day = process_diagnostics(
    bgc,
    solution;
    process=Growth,
    tracer=:P_1,
    normalization=:plankton,
    times=range(2day, 3day; length=25),
    auxiliary,
)
rates = sum.(final_day.values)
mean_rate = sum(diff(final_day.times) .* (rates[1:(end - 1)] .+ rates[2:end]) ./ 2) / day
mean_rate * day
