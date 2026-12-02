using Agate.Diagnostics
using Agate.Runtime: active_parameters, ode_problem, parameterized
using ForwardDiff
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode

@testset "Process diagnostics" begin
    selectors = (
        :Growth, :Grazing, :Mortality, :Consumption, :NutrientUptake, :Remineralization
    )
    @test all(in(names(Agate.Diagnostics)), selectors)
    @test all(
        name -> getproperty(Agate.Diagnostics, name) === getproperty(Agate.Processes, name),
        selectors,
    )

    bgc = runtime_npz_model()
    state = runtime_npz_test_state()
    auxiliary = (PAR=100.0,)
    params = bgc.parameters
    catalogue = diagnostic_catalogue(bgc)
    @test length(catalogue) == 7 # 2 growth, 4 grazing, 1 remineralization
    @test Set(entry.process for entry in catalogue) ==
        Set((:growth_P, :grazing_Z_on_P, :remineralization))
    for (kind, name) in (
        (Growth, :growth_P),
        (Grazing, :grazing_Z_on_P),
        (Remineralization, :remineralization),
    )
        @test keys(process_diagnostics(bgc; process=kind)) ==
            keys(process_diagnostics(bgc; process=name))
    end
    @test keys(process_diagnostics(bgc; process=(Growth, :remineralization))) ==
        keys(process_diagnostics(bgc; process=(:growth_P, :remineralization)))
    @test keys(process_diagnostics(bgc; tracer=:P)) ==
        keys(process_diagnostics(bgc; tracer=(:P_1, :P_2), quantity=:tendency))
    @test keys(process_diagnostics(bgc; tracer=(:P, :P_1))) ==
        keys(process_diagnostics(bgc; tracer=:P))

    # All signed, routed contributions recover the prognostic tendencies.
    tendency = process_diagnostics(bgc; quantity=:tendency)
    rates = tendency(state; auxiliary)
    for (tracer, expected) in pairs(model_tendencies(bgc, runtime_npz_args()))
        actual = sum(
            rate for (label, rate) in zip(keys(tendency), rates) if label.tracer === tracer
        )
        @test isapprox(actual, expected; atol=1e-18, rtol=1e-12)
    end

    growth_selection = (process=:growth_P, participants=(plankton=:P_1,))
    growth = process_diagnostics(bgc; growth_selection...)
    specific_growth = process_diagnostics(bgc; growth_selection..., normalization=:plankton)
    mu, alpha, half = params.maximum_growth_rate[1],
    params.alpha[1],
    params.nutrient_half_saturation[1]
    function growth_factor(mu, N, PAR)
        light = alpha * PAR
        return mu * light / sqrt(mu^2 + light^2) * N / (half + N)
    end
    expected_growth = growth_factor(mu, state.N, auxiliary.PAR)
    @test only(@inferred(specific_growth(state; auxiliary))) ≈ expected_growth
    @test only(growth(state; auxiliary)) ≈ expected_growth * state.P_1
    absent = merge(state, (P_1=0.0,))
    @test only(growth(absent; auxiliary)) == 0
    @test only(specific_growth(absent; auxiliary)) ≈ expected_growth

    selection = (process=:grazing_Z_on_P, participants=(consumer=:Z_1, resource=:P_1))
    grazing = process_diagnostics(bgc; selection...)
    specific_grazing = process_diagnostics(bgc; selection..., normalization=:all)
    @test map(label -> label.normalizer, keys(specific_grazing)) == (:P_1, :Z_1)
    @test keys(
        process_diagnostics(bgc; selection..., normalization=(:inventory, :consumer))
    ) == keys(specific_grazing)
    pal = params.palatability_matrix[1, 1]
    other_pal = params.palatability_matrix[1, 2]
    grazing_rate(s) =
        params.maximum_predation_rate[1] * pal * s.Z_1 /
        (params.holling_half_saturation[1] + pal * s.P_1 + other_pal * s.P_2)
    for s in (state, absent)
        expected = grazing_rate(s)
        @test only(grazing(s; auxiliary)) ≈ expected * s.P_1
        prey_rate, consumer_rate = specific_grazing(s; auxiliary)
        @test prey_rate ≈ expected
        @test consumer_rate ≈ expected * s.P_1 / s.Z_1
    end
    consumer_absent = merge(state, (Z_1=0.0,))
    @test specific_grazing(consumer_absent; auxiliary)[2] ≈
        specific_grazing(state; auxiliary)[2]
    retained = process_diagnostics(bgc; selection..., quantity=:tendency, tracer=:Z_1)
    @test only(retained(state; auxiliary)) ≈
        only(grazing(state; auxiliary)) * params.assimilation_matrix[1, 1]
    specific_loss = process_diagnostics(
        bgc;
        process=Grazing,
        participants=selection.participants,
        tracer=:P_1,
        normalization=:inventory,
    )
    @test only(specific_loss(absent; auxiliary)) ≈ -grazing_rate(absent)
    @test only(process_diagnostics(bgc; process=:remineralization)(state; auxiliary)) ≈
        state.D * params.detritus_remineralization
    @test_throws ArgumentError process_diagnostics(bgc; process=:not_a_process)
    @test_throws ArgumentError process_diagnostics(bgc; tracer=:P_1, quantity=:flux)
    @test_throws ArgumentError process_diagnostics(bgc; tracer=(:P_1, :unknown))
    @test_throws ArgumentError process_diagnostics(
        bgc; growth_selection..., normalization=:consumer
    )
    @test_throws ArgumentError growth(state)
    @test_throws DimensionMismatch growth([1.0]; auxiliary)

    # Reuse the same selected evaluator with a changing parameter vector and forcing.
    active = active_parameters(bgc; maximum_growth_rate=(:P_1,))
    objective(x) = only(
        specific_growth(
            state, parameterized(bgc, [x]; active_parameters=active); auxiliary
        ),
    )
    delta = mu * 1e-4
    @test ForwardDiff.derivative(objective, mu) ≈
        (objective(mu + delta) - objective(mu - delta)) / (2delta) rtol = 1e-6
    p = [1.5mu]
    current = parameterized(bgc, p; active_parameters=active)
    current_growth = process_diagnostics(
        current; growth_selection..., normalization=:plankton
    )
    @test only(current_growth(state; auxiliary)) == objective(only(p))
    forcing = (PAR=t -> 100.0 + t / day,)
    problem = ode_problem(
        bgc, runtime_npz_u0(), (0.0, day); p, active_parameters=active, auxiliary=forcing
    )
    sol = solve(problem, Tsit5(); saveat=day / 2)
    @test successful_retcode(sol)
    current = parameterized(bgc, sol.prob.p; active_parameters=active)
    trajectory = process_diagnostics(
        current,
        sol;
        process=Growth,
        participants=(plankton=:P_1,),
        normalization=:plankton,
        auxiliary=forcing,
    )
    @test trajectory.keys == keys(specific_growth)
    @test trajectory.times == sol.t
    for (value, u, t) in zip(trajectory.values, sol.u, sol.t)
        @test only(value) ≈ growth_factor(only(p), u[1], forcing.PAR(t))
    end
    sampled = process_diagnostics(
        current,
        sol;
        growth_selection...,
        normalization=:plankton,
        times=[day / 4],
        auxiliary=forcing,
    )
    @test only(only(sampled.values)) ≈
        only(specific_growth(sol(day / 4), current; auxiliary=forcing, t=day / 4))
    budget = process_diagnostics(current, sol; tracer=:P_1, auxiliary=forcing)
    for (values, u, t) in zip(budget.values, sol.u, sol.t)
        expected = current(Val(:P_1), 0, 0, 0, t, u..., forcing.PAR(t))
        @test isapprox(sum(values), expected; atol=1e-18, rtol=1e-12)
    end
end

@testset "Diagnostic reconstruction and construction traits" begin
    family = TestNPZFamily()
    plankton_pfts = (P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],))
    bgc, recipe = Agate.Construction.construct_plus_recipe(family; plankton_pfts)
    replayed = Agate.Construction.construct(family, recipe)
    @test diagnostic_catalogue(bgc) == diagnostic_catalogue(replayed)
    # Default runtime NPZ fixture uses two phytoplankton and two zooplankton classes.
    state = runtime_npz_test_state()
    auxiliary = (PAR=100.0,)
    selection = (process=:grazing_Z_on_P, participants=(consumer=:Z_1, resource=:P_1))
    @test process_diagnostics(bgc; selection...)(state; auxiliary) ==
        process_diagnostics(replayed; selection...)(state; auxiliary)
    traits = Agate.Construction.active_traits(
        family, recipe; trait_selection=(specificity=(:Z_1,),)
    )
    tau = traits.values .+ 0.1
    p = Agate.Construction.realize_trait_parameters(traits, tau)
    updated = Agate.Construction.construct(
        family; plankton_pfts, parameter_overrides=(specificity=(Z_1=only(tau),),)
    )
    diagnostic = process_diagnostics(traits.bgc; selection...)
    current = parameterized(traits.bgc, p; active_parameters=traits.active_parameters)
    @test only(diagnostic(state, current; auxiliary)) ≈
        only(process_diagnostics(updated; selection...)(state; auxiliary))
end
