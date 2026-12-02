using Agate
using Onyx
using BenchmarkTools
using Agate.Diagnostics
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
    # Separate the one-off selection cost from evaluating preselected rates.
    history = (t=[0.0], u=[u])
    selected = Agate.Diagnostics._select_diagnostics(bgc, NPP, :P_1, true)
    println("Selected specific production (evaluation only)")
    @btime Agate.Diagnostics._evaluate_diagnostics(
        $selected, $bgc, $u, $(values(auxiliary))
    )
    println("Specific production (selection and evaluation)")
    @btime biogeochemical_diagnostics(
        $bgc, $history, NPP; tracer=:P_1, specific=true, auxiliary=$auxiliary
    )
    println("All routed tendencies (selection and evaluation)")
    @btime biogeochemical_diagnostics($bgc, $history, Tendency; auxiliary=$auxiliary)
end
