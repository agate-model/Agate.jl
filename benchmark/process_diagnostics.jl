using Agate
using Onyx
using BenchmarkTools
using Agate.Diagnostics
using Agate.Processes: Growth
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers

# Use the same Onyx state for the baseline (no diagnostic calls), a selected
# diagnostic, and the full set of routed contributions. Run the baseline at the
# parent revision as well to measure the feature's diagnostic-off cost.
function benchmark_tendency(bgc, state, auxiliary)
    args = (0, 0, 0, 0, state..., auxiliary.PAR)
    return bgc(Val(:P_1), args...)
end

bgc = Onyx.construct()
state = (N=7.0, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05)
u = Tuple(state[name] for name in required_biogeochemical_tracers(bgc))
auxiliary = (PAR=100.0,)

println("Prognostic P_1 tendency, no diagnostics")
@btime benchmark_tendency($bgc, $u, $auxiliary)

if "--baseline-only" ∉ ARGS
    selected = process_diagnostics(
        bgc; process=Growth, participants=(plankton=:P_1,), normalization=:plankton
    )
    all_rates = process_diagnostics(bgc; quantity=:tendency)
    println("Selected specific growth rate")
    @btime $selected($u; auxiliary=$auxiliary)
    println("All routed tendencies")
    @btime $all_rates($u; auxiliary=$auxiliary)
end
