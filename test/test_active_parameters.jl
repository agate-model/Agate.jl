using Agate
using Test
using Adapt

using OceanBioME:
    Biogeochemistry, BoxModel, BoxModelGrid, PrescribedPhotosyntheticallyActiveRadiation

using Oceananigans.Biogeochemistry:
    biogeochemical_drift_velocity,
    biogeochemical_transition,
    required_biogeochemical_auxiliary_fields,
    required_biogeochemical_tracers
using Oceananigans.Units: day
using Oceananigans.Fields: ConstantField
using Oceananigans: Clock, set!, compute!
using Agate.Diagnostics: NPP, biogeochemical_fields, biogeochemical_diagnostics

@testset "parameterized BGC" begin
    mu0 = 0.7 / day
    base_bgc = npzd_growth_fixture(; mu=mu0)

    active_growth = Agate.Runtime.active_parameters(base_bgc; maximum_growth_rate=(:P_1,))
    p = [mu0]
    bgc_p = Agate.Runtime.parameterized(base_bgc, p; active_parameters=active_growth)

    args = npzd_args()
    base_tendency = base_bgc(Val(:P_1), args...)
    active_tendency = bgc_p(Val(:P_1), args...)

    @test active_tendency ≈ base_tendency
    @test iszero(bgc_p(Val(:T), args...))
    @test bgc_p.parameters.maximum_growth_rate[1] == p[1]
    @test bgc_p.parameters.maximum_growth_rate[2] ==
        base_bgc.parameters.maximum_growth_rate[2]

    p_fast = [2mu0]
    fast_bgc = Agate.Runtime.parameterized(
        base_bgc, p_fast; active_parameters=active_growth
    )
    fast_tendency = fast_bgc(Val(:P_1), args...)

    @test fast_tendency != base_tendency
    @test required_biogeochemical_tracers(fast_bgc) ==
        required_biogeochemical_tracers(base_bgc)
    @test required_biogeochemical_auxiliary_fields(fast_bgc) ==
        required_biogeochemical_auxiliary_fields(base_bgc)
    @test biogeochemical_drift_velocity(fast_bgc, Val(:P_1)) ==
        biogeochemical_drift_velocity(base_bgc, Val(:P_1))
    @test Agate.Introspection.tracer_groups(fast_bgc) ==
        Agate.Introspection.tracer_groups(base_bgc)

    # Host fields can include unrelated tracers and list auxiliary inputs first.
    fields = map(ConstantField, (; T=1.0, PAR=100.0, npzd_state()...))
    grid, clock = BoxModelGrid(), Clock(; time=0.0)
    for (model, expected) in ((base_bgc, base_tendency), (fast_bgc, fast_tendency))
        for biology in (model, Biogeochemistry(model))
            tendency(name) =
                biogeochemical_transition(1, 1, 1, grid, biology, Val(name), clock, fields)
            @test tendency(:P_1) ≈ expected
            @test iszero(tendency(:T))
        end
    end

    adapted_bgc = Adapt.adapt(identity, fast_bgc)
    @test adapted_bgc(Val(:P_1), args...) ≈ fast_tendency
    @test Adapt.adapt(Array, base_bgc)(Val(:P_1), args...) ≈ base_tendency
    # The wrapped runtime should have dropped the construction-only input plan.
    @test_throws "original constructed model" Agate.Runtime.active_parameters(
        fast_bgc.bgc; optimum_predator_prey_ratio=true
    )
end

@testset "Runtime parameter names matching wrapper fields" begin
    pool = Agate.Components.Pool(:nitrogen)
    transfer = Agate.Processes.Remineralization(
        Agate.Processes.Linear();
        sources=(:A, :B, :C),
        destination=:N,
        bindings=(rate=(A=:base, B=:p, C=:map),),
    )
    baseline = (base=1.0, p=2.0, map=3.0)
    definition = Agate.ModelDefinition(;
        components=(A=pool, B=pool, C=pool, N=pool),
        processes=(; transfer),
        parameter_definitions=map(Agate.Parameters.Parameter, baseline),
    )
    bgc = Agate.Construction.construct(definition)
    active = Agate.Runtime.active_parameters(bgc; base=true)
    runtime = Agate.Runtime.parameterized(bgc, [4.0]; active_parameters=active)
    for model in (runtime, Adapt.adapt(identity, runtime))
        ap = model.parameters
        @test Set(propertynames(ap)) == Set(keys(baseline))
        @test (ap.base, ap.p, ap.map) == (4.0, 2.0, 3.0)
        test_tendencies(
            model, (A=1.0, B=1.0, C=1.0, N=0.0), (A=-4.0, B=-2.0, C=-3.0, N=9.0)
        )
    end
end

@testset "parameterized BGC OceanBioME compatibility" begin
    grid = BoxModelGrid()
    mu0 = 0.7 / day
    base_bgc = npzd_growth_fixture(; mu=mu0, grid)

    active_growth = Agate.Runtime.active_parameters(base_bgc; maximum_growth_rate=(:P_1,))
    p = copy(active_growth.values)
    bgc_p = Agate.Runtime.parameterized(base_bgc, p; active_parameters=active_growth)

    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100.0))
    bgc_model = Biogeochemistry(bgc_p; light_attenuation)

    box_model = BoxModel(; grid, biogeochemistry=bgc_model)

    state, auxiliary = npzd_state(), (PAR=100.0,)
    set!(box_model; state...)
    field = only(biogeochemical_fields(box_model, NPP; tracer=:P_1))
    for mu in (mu0, 2mu0)
        p[1] = mu
        compute!(field)
        rebuilt = npzd_model(; parameters=(maximum_growth_rate=[mu, mu0],))
        expected = only(diagnostic_at(rebuilt, state, NPP; tracer=:P_1, auxiliary))
        @test field[1, 1, 1] ≈ expected
    end
end

@testset "ODE problem active parameters" begin
    mu = 0.7 / day
    bgc = npzd_growth_fixture(; mu)
    state = (; npzd_state()..., P_2=0.03, Z_2=0.02)
    auxiliary = (PAR=100.0,)
    indices = Agate.Introspection.tracer_indices(bgc)
    growth = Agate.Runtime.active_parameters(bgc; maximum_growth_rate=(:P_1,))
    p = copy(growth.values)
    problem = Agate.Runtime.ode_problem(
        bgc, state, (0.0, day); p, active_parameters=growth, auxiliary
    )
    du = initial_rhs(problem)
    @test all(isapprox.(du, values(model_tendencies(bgc, state; auxiliary))))
    fast = npzd_model(; parameters=(maximum_growth_rate=[2mu, mu],))
    du_fast = initial_rhs(problem, [2mu])
    @test all(isapprox.(du_fast, values(model_tendencies(fast, state; auxiliary))))
    @test du_fast[indices.P_1] != du[indices.P_1]
    @test_throws DimensionMismatch problem.f(du, [problem.u0; 0.0], p, 0.0)

    rates = biogeochemical_diagnostics(bgc, NPP; tracer=:P_1)
    fixed = Agate.Runtime.ode_problem(
        bgc,
        state,
        day;
        p,
        active_parameters=growth,
        auxiliary,
        fixed_tracers=(:N,),
        diagnostics=rates,
    )
    du_fixed = initial_rhs(fixed, [2mu])
    @test iszero(du_fixed[indices.N])
    @test du_fixed[indices.P_1] == du_fast[indices.P_1]
    @test du_fixed[end] ≈ only(diagnostic_at(fast, state, NPP; tracer=:P_1, auxiliary))

    # Rebuild from scientific overrides so the two paths cannot share a bad active index.
    matrix = copy(bgc.parameters.palatability_matrix)
    matrix[1, 1] *= 3
    rate = 2bgc.parameters.detritus_remineralization
    for (selector, value, overrides) in (
        ((detritus_remineralization=true,), rate, (detritus_remineralization=rate,)),
        (
            (palatability_matrix=((:Z_1, :P_1),),),
            matrix[1, 1],
            (palatability_matrix=matrix,),
        ),
    )
        active = Agate.Runtime.active_parameters(
            bgc; maximum_growth_rate=(:P_1,), selector...
        )
        updated = Agate.Runtime.ode_problem(
            bgc, state, day; p=[mu, value], active_parameters=active, auxiliary
        )
        rebuilt = npzd_model(; parameters=(; maximum_growth_rate=mu, overrides...))
        expected = model_tendencies(rebuilt, state; auxiliary)
        actual = initial_rhs(updated)
        @test all(isapprox.(actual, values(expected)))
        @test !isapprox(actual, du)
    end
    @test_throws ArgumentError Agate.Runtime.ode_problem(
        bgc, problem.u0[1:(end - 1)], day; auxiliary
    )
end

@testset "ODE problem named initial conditions" begin
    bgc = npzd_growth_fixture()
    state = npzd_state()
    named = (;
        Z_2=state.Z_2, P_1=state.P_1, N=state.N, Z_1=state.Z_1, D=state.D, P_2=state.P_2
    )
    tspan, auxiliary = (0.0, day), (; PAR=100.0)
    active = Agate.Runtime.active_parameters(bgc; maximum_growth_rate=(:P_1,))
    p = copy(active.values)

    from_names = Agate.Runtime.ode_problem(
        bgc, named, tspan; p, active_parameters=active, auxiliary
    )
    from_vector = Agate.Runtime.ode_problem(
        bgc, npzd_u0(), tspan; p, active_parameters=active, auxiliary
    )
    @test from_names.u0 == from_vector.u0
    @test Agate.Runtime.ode_problem(bgc, named, day; auxiliary).tspan == tspan
    @test Agate.Runtime.ode_problem(bgc, named, (day, 2day); auxiliary).tspan == (day, 2day)
    @test initial_rhs(from_names) ≈ initial_rhs(from_vector)

    @test eltype(
        Agate.Runtime.ode_problem(bgc, npzd_state(Float32), tspan; auxiliary).u0
    ) === Float32

    rates = biogeochemical_diagnostics(bgc, NPP; tracer=:P_1)
    @test Agate.Runtime.ode_problem(bgc, named, tspan; auxiliary, diagnostics=rates).u0 ==
        [from_vector.u0; 0.0]

    shifted = view(zeros(7), Base.IdentityUnitRange(2:7))
    @test_throws ArgumentError Agate.Runtime.ode_problem(bgc, shifted, tspan; auxiliary)
    @test_throws ArgumentError Agate.Runtime.ode_problem(bgc, (; N=7.0), tspan)
    @test_throws ArgumentError Agate.Runtime.ode_problem(
        bgc, merge(state, (; unexpected=1.0)), tspan
    )
end

@testset "active parameter selector validation" begin
    base_bgc = npzd_model()
    for name in
        (:specificity, :protection, :optimum_predator_prey_ratio, :assimilation_efficiency)
        @test !hasproperty(base_bgc.parameters, name)
    end

    derived = Agate.Runtime.active_parameters(base_bgc; optimum_predator_prey_ratio=true)
    direct = Agate.Runtime.active_parameters(base_bgc; palatability_matrix=true)
    p = Agate.Runtime.realize_parameters(derived, derived.values)
    @test p == Agate.Runtime.realize_parameters(direct, direct.values) == direct.values
    @test direct.parameter_map(direct.values) === direct.values
    @test_throws ArgumentError Agate.Runtime.realize_parameters(direct, Float64[])
    @test_throws ArgumentError Agate.Runtime.parameterized(
        base_bgc, derived.values; active_parameters=derived
    )
    matrix = copy(base_bgc.parameters.palatability_matrix)
    fixed = npzd_model(; parameters=(palatability_matrix=matrix,))
    @test_throws ArgumentError Agate.Runtime.parameterized(
        fixed, p; active_parameters=derived
    )
    for active in (direct, derived)
        @test active isa Agate.Runtime.ActiveParameterSet
        runtime = Agate.Runtime.parameterized(base_bgc, p; active_parameters=active)
        @test runtime(Val(:P_1), npzd_args()...) ≈ base_bgc(Val(:P_1), npzd_args()...)
    end

    for invalid in (
        (palatability_matrix=false,),
        (maximum_growth_rate=((:P_1, :P_2, :extra),),),
        (detritus_remineralization=false,),
        (not_a_parameter=true,),
        (maximum_growth_rate=(:P_1, :P_1),),
        (palatability_matrix=((:Z_1, :P_1), (:Z_1, :P_1)),),
        (maximum_growth_rate=(P_1=true,),),
    )
        @testset "Invalid selection $invalid" begin
            @test_throws ArgumentError Agate.Runtime.active_parameters(base_bgc; invalid...)
        end
    end

    @test_throws ArgumentError Agate.Runtime.parameterized(base_bgc, [1.0])
    active_growth = Agate.Runtime.active_parameters(base_bgc; maximum_growth_rate=(:P_1,))
    for invalid in (Base.IdentityUnitRange(0:0), [1.0, 2.0], [-1.0])
        @test_throws ArgumentError Agate.Runtime.parameterized(
            base_bgc, invalid; active_parameters=active_growth
        )
    end
end

@testset "active parameter set" begin
    base_bgc = npzd_model()

    active = Agate.Runtime.active_parameters(
        base_bgc;
        maximum_growth_rate=true,
        detritus_remineralization=true,
        palatability_matrix=((:Z_1, :P_1), (:Z_1, :P_2), (:Z_2, :P_1)),
        assimilation_matrix=((:Z_1, :P_1),),
    )

    @test active.labels == (
        "maximum_growth_rate.P_1",
        "maximum_growth_rate.P_2",
        "detritus_remineralization",
        "palatability_matrix[Z_1, P_1]",
        "palatability_matrix[Z_1, P_2]",
        "palatability_matrix[Z_2, P_1]",
        "assimilation_matrix[Z_1, P_1]",
    )

    selected_values(bgc) = [
        bgc.parameters.maximum_growth_rate[1],
        bgc.parameters.maximum_growth_rate[2],
        bgc.parameters.detritus_remineralization,
        bgc.parameters.palatability_matrix[1, 1],
        bgc.parameters.palatability_matrix[1, 2],
        bgc.parameters.palatability_matrix[2, 1],
        bgc.parameters.assimilation_matrix[1, 1],
    ]
    @test length(active) == 7
    @test active.values == selected_values(base_bgc)

    p = copy(active.values)
    p[1] *= 2
    p[3] *= 2
    p[4] *= 3
    p[7] = 0.8

    bgc_p = Agate.Runtime.parameterized(base_bgc, p; active_parameters=active)

    @test selected_values(bgc_p) == p

    @test bgc_p.parameters.palatability_matrix[2, 2] ==
        base_bgc.parameters.palatability_matrix[2, 2]
    for name in (:maximum_growth_rate, :palatability_matrix, :assimilation_matrix)
        a = getproperty(bgc_p.parameters, name)
        @test all(
            Agate.Runtime.parameter_at(a, Val(Tuple(i))) == a[Tuple(i)...] for
            i in CartesianIndices(axes(a))
        )
    end
    active_interaction = Agate.Introspection.interaction_matrix(bgc_p, :palatability_matrix)
    @test (active_interaction.rows, active_interaction.columns) ==
        ([:Z_1, :Z_2], [:P_1, :P_2])
    @test active_interaction.matrix[1, 1] == p[4]
end

@testset "named-PFT runtime active parameters" begin
    named_bgc = npzd_model(;
        plankton_pfts=(; P=(diat=[2.0], dino=[10.0]), Z=(microzoo=[20.0], mesozoo=[100.0]))
    )
    flat_bgc = npzd_model(; plankton_pfts=(; P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],)))

    function runtime_active(bgc, producers, consumers)
        producer_1, producer_2 = producers
        consumer_1, consumer_2 = consumers
        return Agate.Runtime.active_parameters(
            bgc;
            maximum_growth_rate=(producer_1, producer_2),
            palatability_matrix=((consumer_1, producer_1),),
            assimilation_matrix=((consumer_2, producer_2),),
        )
    end

    named_active = runtime_active(named_bgc, (:diat_1, :dino_1), (:microzoo_1, :mesozoo_1))
    flat_active = runtime_active(flat_bgc, (:P_1, :P_2), (:Z_1, :Z_2))

    @test named_active.labels == (
        "maximum_growth_rate.diat_1",
        "maximum_growth_rate.dino_1",
        "palatability_matrix[microzoo_1, diat_1]",
        "assimilation_matrix[mesozoo_1, dino_1]",
    )
    @test named_active.values == flat_active.values

    p = copy(named_active.values)
    p[1] *= 1.2
    p[3] *= 0.8
    p[4] *= 0.9

    named_to_flat = (N=:N, D=:D, diat_1=:P_1, dino_1=:P_2, microzoo_1=:Z_1, mesozoo_1=:Z_2)
    flat_state = (; npzd_state()..., P_2=0.03, Z_2=0.02)
    @test_throws ArgumentError Agate.Runtime.parameterized(
        flat_bgc, p; active_parameters=named_active
    )
    @test_throws ArgumentError Agate.Runtime.ode_problem(
        flat_bgc, flat_state, day; p, active_parameters=named_active, auxiliary=(PAR=100.0,)
    )
    named_state = map(name -> flat_state[name], named_to_flat)
    function rhs(bgc, active, state)
        auxiliary = (PAR=100.0,)
        problem = Agate.Runtime.ode_problem(
            bgc, state, day; p, active_parameters=active, auxiliary
        )
        tracers = Tuple(Agate.Introspection.tracer_names(bgc))
        result = NamedTuple{tracers}(initial_rhs(problem))
        runtime = Agate.Runtime.parameterized(bgc, p; active_parameters=active)
        test_tendencies(runtime, state, result; auxiliary)
        return result
    end
    named_rhs = rhs(named_bgc, named_active, named_state)
    flat_rhs = rhs(flat_bgc, flat_active, flat_state)
    @test all(named_rhs[named] ≈ flat_rhs[flat] for (named, flat) in pairs(named_to_flat))
end
