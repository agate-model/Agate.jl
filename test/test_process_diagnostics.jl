using Agate.Diagnostics
using Agate.Runtime: active_parameters, ode_problem, parameterized
using ForwardDiff
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode, remake
using DiffEqCallbacks: SavedValues, SavingCallback

@testset "Process diagnostics" begin
    selectors = (:Growth, :Grazing, :Mortality, :Consumption, :NutrientUptake, :Remineralization)
    @test all(in(names(Agate.Diagnostics)), selectors)
    @test all(
        name -> getproperty(Agate.Diagnostics, name) === getproperty(Agate.Processes, name),
        selectors,
    )

    bgc = runtime_npz_model()
    state = runtime_npz_test_state()
    auxiliary = (PAR=100.0,)
    params = bgc.parameters
    history = (t=[0.0, 1.0], u=[state, merge(state, (P_1=0.0,))])
    for (kind, name) in ((Growth, :growth_P), (Grazing, :grazing_Z_on_P),
                         (Remineralization, :remineralization))
        @test biogeochemical_diagnostics(bgc, history, kind; auxiliary) ==
            biogeochemical_diagnostics(bgc, history, name; auxiliary)
    end
    @test biogeochemical_diagnostics(bgc, history, (Growth, :remineralization); auxiliary) ==
        biogeochemical_diagnostics(bgc, history, (:growth_P, :remineralization); auxiliary)
    @test diagnostic_at(bgc, state, Tendency; tracer=(:P, :P_1), auxiliary) ==
        diagnostic_at(bgc, state, Tendency; tracer=:P, auxiliary)

    # The raw process output is always a tracer-indexed tendency, including
    # when no tracer filter is specified.
    tendency = diagnostic_at(bgc, state, Tendency; auxiliary)
    expected = model_tendencies(bgc, runtime_npz_args())
    @test Set(keys(tendency)) == Set(keys(expected))
    @test all(isapprox(tendency[name], value; atol=1e-18, rtol=1e-12) for (name, value) in pairs(expected))
    growth = diagnostic_at(bgc, state, Growth; auxiliary)
    @test growth.N < 0 && growth.P_1 > 0
    @test diagnostic_at(bgc, state, Growth; tracer=:P_1, auxiliary) == (P_1=growth.P_1,)
    @test diagnostic_at(bgc, state, Remineralization; auxiliary).D ≈ -state.D * params.detritus_remineralization

    mu, alpha, half = params.maximum_growth_rate[1], params.alpha[1], params.nutrient_half_saturation[1]
    function growth_factor(mu, N, PAR)
        light = alpha * PAR
        return mu * light / sqrt(mu^2 + light^2) * N / (half + N)
    end
    expected_growth = growth_factor(mu, state.N, auxiliary.PAR)
    npp = biogeochemical_diagnostics(bgc, history, NPP; tracer=:P_1, auxiliary)
    @test npp.keys == (:P_1,)
    @test only.(npp.values) ≈ [expected_growth * state.P_1, 0.0]
    specific_npp = biogeochemical_diagnostics(bgc, history, NPP; tracer=:P_1, specific=true, auxiliary)
    @test only.(specific_npp.values) ≈ fill(expected_growth, 2)
    @test biogeochemical_diagnostics(bgc, history, NPP; tracer=:P_1, normalize_by=:P_1, auxiliary) == specific_npp
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, history, NPP; tracer=:P_1, normalize_by=:N, auxiliary)
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, history, NPP; tracer=:P_1, normalize_by=:P, auxiliary)
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, history, Light; tracer=:P_1, normalize_by=:P_1, auxiliary)
    absent = last(history.u)
    consumer_absent = merge(state, (Z_1=0.0,))
    function specific_ingestion(s, j, k)
        food = sum(params.palatability_matrix[j, l] * s[Symbol("P_$l")] for l in 1:2)
        return params.maximum_predation_rate[j] * params.palatability_matrix[j, k] /
               (params.holling_half_saturation[j] + food)
    end
    grazing_history = (t=[0.0, 1.0, 2.0], u=[state, absent, consumer_absent])
    for (selector, tracer, expected) in (
        (GrazingLoss, :P_1, s -> sum(specific_ingestion(s, j, 1) * s[Symbol("Z_$j")] for j in 1:2)),
        (GrazingGain, :Z_1, s -> sum(params.assimilation_matrix[1, k] * specific_ingestion(s, 1, k) * s[Symbol("P_$k")] for k in 1:2)),
    )
        absolute = biogeochemical_diagnostics(bgc, grazing_history, selector; tracer, auxiliary)
        specific_rate = biogeochemical_diagnostics(bgc, grazing_history, selector; tracer, specific=true, auxiliary)
        @test only.(specific_rate.values) ≈ expected.(grazing_history.u)
        @test only.(absolute.values) ≈ [expected(s) * s[tracer] for s in grazing_history.u]
    end
    for (selector, expected) in ((Light, alpha * auxiliary.PAR / sqrt(mu^2 + (alpha * auxiliary.PAR)^2)),
                                 (NutrientResponse, state.N / (half + state.N)))
        factor = biogeochemical_diagnostics(bgc, history, selector; tracer=:P_1, auxiliary)
        @test only.(factor.values) ≈ fill(expected, 2)
    end
    @test biogeochemical_diagnostics(bgc, history, NPP; tracer=:P, auxiliary) ==
        biogeochemical_diagnostics(bgc, history, NPP; tracer=(:P_1, :P_2), auxiliary)
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, history, Photosynthesis; auxiliary)
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, history, Grazing; specific=true, auxiliary)

    @test_throws ArgumentError biogeochemical_diagnostics(bgc, history, :not_a_process; auxiliary)
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, history, Growth; tracer=(:P_1, :unknown), auxiliary)
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, history, NPP)
    @test_throws DimensionMismatch diagnostic_at(bgc, [1.0], NPP; auxiliary)

    # The common numerical evaluator remains concrete and differentiable with active parameters.
    selected = Agate.Diagnostics._select_diagnostics(bgc, NPP, :P_1, true)
    @test only(@inferred(Agate.Diagnostics._evaluate_diagnostics(selected, bgc, state, (auxiliary.PAR,)))) ≈ expected_growth
    active = active_parameters(bgc; maximum_growth_rate=(:P_1,))
    objective(x) = diagnostic_at(parameterized(bgc, [x]; active_parameters=active), state, NPP; tracer=:P_1, specific=true, auxiliary).P_1
    delta = mu * 1e-4
    @test ForwardDiff.derivative(objective, mu) ≈
        (objective(mu + delta) - objective(mu - delta)) / (2delta) rtol=1e-6
    p = [1.5mu]
    forcing = (PAR=t -> 100.0 + t / day,)
    problem = ode_problem(
        bgc, runtime_npz_u0(), (0.0, day); p, active_parameters=active, auxiliary=forcing,
    )
    # Sample during the solve, including the active parameters supplied by remake.
    rates = biogeochemical_diagnostics(bgc, NPP; tracer=:P_1, specific=true)
    @test keys(rates) == (:NPP_P_1_specific,)
    problem = remake(problem; p=[1.6mu])
    current = parameterized(bgc, problem.p; active_parameters=active)
    saved = SavedValues(Float64, typeof(rates(current, problem.u0; auxiliary=forcing)))
    sample(u, t, integrator) = rates(
        parameterized(bgc, integrator.p; active_parameters=active), u; auxiliary=forcing, t
    )
    times = [0.0, day / 2, day]
    callback = SavingCallback(sample, saved; saveat=times, save_start=true, save_end=true)
    sol = solve(problem, Tsit5(); saveat=times, callback)
    @test successful_retcode(sol)
    @test saved.t == sol.t == times
    @test only.(saved.saveval) ≈ [growth_factor(only(problem.p), u[1], forcing.PAR(t)) for (u, t) in zip(sol.u, sol.t)]
    # Retain the trajectory path until the integrated diagnostic AD test passes.
    trajectory = biogeochemical_diagnostics(current, sol, NPP; tracer=:P_1, specific=true, auxiliary=forcing)
    @test only.(saved.saveval) ≈ only.(trajectory.values)
end

@testset "Diagnostic reconstruction and construction traits" begin
    family = TestNPZFamily()
    plankton_pfts = (P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],))
    bgc, recipe = Agate.Construction.construct_plus_recipe(family; plankton_pfts)
    replayed = Agate.Construction.construct(family, recipe)
    # Default runtime NPZ fixture uses two phytoplankton and two zooplankton classes.
    state = runtime_npz_test_state()
    auxiliary = (PAR=100.0,)
    @test diagnostic_at(bgc, state, GrazingGain; auxiliary) ==
        diagnostic_at(replayed, state, GrazingGain; auxiliary)
    traits = Agate.Construction.active_traits(family, recipe; trait_selection=(specificity=(:Z_1,),))
    tau = traits.values .+ 0.1
    p = Agate.Construction.realize_trait_parameters(traits, tau)
    updated = Agate.Construction.construct(
        family; plankton_pfts, parameter_overrides=(specificity=(Z_1=only(tau),),)
    )
    current = parameterized(traits.bgc, p; active_parameters=traits.active_parameters)
    @test diagnostic_at(current, state, GrazingGain; auxiliary).Z_1 ≈
        diagnostic_at(updated, state, GrazingGain; auxiliary).Z_1
end

# The same scientific mapping can combine independent fixation and respiratory
# loss processes, rather than identifying photosynthesis with net biomass growth.
struct DiagnosticProductionFamily <: Agate.ModelFamilies.AbstractModelFamily end
Agate.ModelFamilies.default_components(::DiagnosticProductionFamily) = runtime_npz_definition().components
function Agate.ModelFamilies.default_processes(::DiagnosticProductionFamily)
    respiration = Mortality(LinearMortality(); plankton=:P, products=Products(:N), bindings=(rate=:respiration_rate,))
    return merge(runtime_npz_definition().processes, (; respiration))
end
Agate.Parameters.parameter_definitions(::DiagnosticProductionFamily) = merge(
    runtime_npz_definition().parameters, (respiration_rate=Parameter(1e-6),),
)
Agate.ModelFamilies.production_processes(::DiagnosticProductionFamily) = (
    NPP=(growth_P=1, respiration=-1), Photosynthesis=(growth_P=1,), Respiration=(respiration=1,),
)

@testset "Explicit production and respiration" begin
    bgc = construct(DiagnosticProductionFamily(); plankton_pfts=(P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],)))
    state = runtime_npz_test_state()
    history = (t=[0.0], u=[state])
    auxiliary = (PAR=100.0,)
    fixation = biogeochemical_diagnostics(bgc, history, Photosynthesis; tracer=:P_1, auxiliary)
    respiration = biogeochemical_diagnostics(bgc, history, Respiration; tracer=:P_1, auxiliary)
    npp = biogeochemical_diagnostics(bgc, history, NPP; tracer=:P_1, auxiliary)
    @test only(only(respiration.values)) ≈ state.P_1 * 1e-6
    @test only(only(npp.values)) ≈ only(only(fixation.values)) - state.P_1 * 1e-6
end

@testset "Self-grazing gain and loss" begin
    components = (P=Plankton(; states=(carbon=:carbon,), reference_state=:carbon, size_structure=[1.0]), D=Pool(:carbon))
    grazing = Consumption(LinearGrazing(); consumers=:P, resources=:P, unassimilated_products=:D,
        bindings=(rate=:rate, palatability=:palatability, assimilation=:assimilation))
    bgc = construct(ModelDefinition(; components, processes=(; grazing), parameters=(
        rate=Parameter(0.25), palatability=Parameter(0.8), assimilation=Parameter(0.6),
    )))
    history = (t=[0.0], u=[(P_1=2.0, D=0.0)])
    for (selector, expected) in ((GrazingLoss, 0.8), (GrazingGain, 0.48), (Grazing, -0.32), (Tendency, -0.32))
        @test diagnostic_at(bgc, only(history.u), selector; tracer=:P_1).P_1 ≈ expected
    end
    for (selector, expected) in ((GrazingLoss, 0.4), (GrazingGain, 0.24))
        @test diagnostic_at(bgc, only(history.u), selector; tracer=:P_1, specific=true).P_1 ≈ expected
    end
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, history, Grazing; tracer=:P_1, specific=true)
end

@testset "Online integrated diagnostic rates" begin
    # A linear mortality model supplies an exact integral, not a second numerical
    # implementation of the same diagnostic expression.
    components = (P=Plankton(; states=(carbon=:carbon,), reference_state=:carbon, size_structure=[1.0]), D=Pool(:carbon))
    mortality = Mortality(LinearMortality(); plankton=:P, products=Products(:D), bindings=(rate=:rate,))
    bgc = construct(ModelDefinition(; components, processes=(; mortality), parameters=(rate=Parameter(0.25),)))
    names = required_biogeochemical_tracers(bgc)
    u0 = [name === :P_1 ? 2.0 : 0.0 for name in names]
    rates = biogeochemical_diagnostics(bgc, (MortalityLoss, Mortality); tracer=:P_1)
    @test keys(rates) == (:MortalityLoss_P_1, :Mortality_P_1)
    tspan = (0.0, 4.0)
    # The shorthand and prepared selection should agree, including no effect on
    # the original prognostic trajectory beyond numerical solver tolerance.
    base, selected, shorthand = map(((), rates, (MortalityLoss,))) do diagnostics
        prob = ode_problem(bgc, u0, tspan; diagnostics)
        solve(prob, Tsit5(); abstol=1e-12, reltol=1e-10, saveat=1.0)
    end
    @test all(successful_retcode, (base, selected, shorthand))
    @test Array(selected)[1:length(u0), :] ≈ Array(base)
    @test Array(shorthand) ≈ Array(selected)[1:end-1, :]
    expected = 2 .* (1 .- exp.(-0.25 .* selected.t))
    @test Array(selected)[end-1, :] ≈ expected
    @test Array(selected)[end, :] ≈ -expected
end
