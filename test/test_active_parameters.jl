using Agate
using Test
using Adapt

using OceanBioME:
    Biogeochemistry, BoxModel, BoxModelGrid, PrescribedPhotosyntheticallyActiveRadiation

using Oceananigans.Biogeochemistry:
    biogeochemical_drift_velocity,
    required_biogeochemical_auxiliary_fields,
    required_biogeochemical_tracers
using Oceananigans.Units: day
using Oceananigans.Fields: ConstantField
using Oceananigans: set!, compute!
using Agate.Diagnostics: NPP, biogeochemical_fields, biogeochemical_diagnostics

@testset "parameterized BGC" begin
    mu0 = 0.7 / day
    base_bgc = runtime_npz_growth_fixture(; mu=mu0)

    active_growth = Agate.Runtime.active_parameters(base_bgc; maximum_growth_rate=(:P_1,))
    p = [mu0]
    bgc_p = Agate.Runtime.parameterized(base_bgc, p; active_parameters=active_growth)

    args = runtime_npz_args()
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

    adapted_bgc = Adapt.adapt(identity, fast_bgc)
    @test adapted_bgc(Val(:P_1), args...) ≈ fast_tendency
    @test Adapt.adapt(Array, base_bgc)(Val(:P_1), args...) ≈ base_tendency
    @test_throws ArgumentError Agate.Runtime.active_parameters(
        fast_bgc.bgc; optimum_predator_prey_ratio=true
    )
end

@testset "Runtime parameter names matching wrapper fields" begin
    baseline = (base=1.0, p=2.0, map=3.0)
    parameters = Agate.Runtime.ActiveParameters(baseline, [4.0], (base=Val(1),))
    for ap in (parameters, Adapt.adapt(identity, parameters))
        @test propertynames(ap) == keys(baseline)
        @test (ap.base, ap.p, ap.map) == (4.0, 2.0, 3.0)
    end
end

@testset "parameterized BGC OceanBioME compatibility" begin
    grid = BoxModelGrid()
    mu0 = 0.7 / day
    base_bgc = runtime_npz_growth_fixture(; mu=mu0, grid)

    active_growth = Agate.Runtime.active_parameters(base_bgc; maximum_growth_rate=(:P_1,))
    p = copy(active_growth.values)
    bgc_p = Agate.Runtime.parameterized(base_bgc, p; active_parameters=active_growth)

    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100.0))
    bgc_model = Biogeochemistry(bgc_p; light_attenuation)

    box_model = BoxModel(; grid, biogeochemistry=bgc_model)

    state, auxiliary = runtime_npz_test_state(), (PAR=100.0,)
    set!(box_model; state...)
    field = only(biogeochemical_fields(box_model, NPP; tracer=:P_1))
    rates = biogeochemical_diagnostics(base_bgc, NPP; tracer=:P_1)
    for mu in (mu0, 2mu0)
        p[1] = mu
        compute!(field)
        @test field[1, 1, 1] ≈ only(rates(bgc_p, state; auxiliary))
    end
end

@testset "ODE problem active parameters" begin
    mu0 = 0.7 / day
    base_bgc = runtime_npz_growth_fixture(; mu=mu0)

    u0 = runtime_npz_u0()
    active_growth = Agate.Runtime.active_parameters(base_bgc; maximum_growth_rate=(:P_1,))
    p = [mu0]

    problem = Agate.Runtime.ode_problem(
        base_bgc,
        u0,
        (0.0, day);
        p,
        active_parameters=active_growth,
        auxiliary=(; PAR=100.0),
    )

    tracer_names = Agate.Introspection.tracer_names(base_bgc)
    p1_index = findfirst(==(:P_1), tracer_names)
    n_index = findfirst(==(:N), tracer_names)

    du = similar(u0)
    problem.f(du, u0, p, 0.0)

    bgc_p = Agate.Runtime.parameterized(base_bgc, p; active_parameters=active_growth)
    expected = [bgc_p(Val(name), 0, 0, 0, 0.0, u0..., 100.0) for name in tracer_names]
    @test all(du .≈ expected)

    p_fast = [2mu0]
    du_fast = similar(u0)
    problem.f(du_fast, u0, p_fast, 0.0)

    @test du_fast[p1_index] != du[p1_index]

    fixed = Agate.Runtime.ode_problem(
        base_bgc,
        u0,
        day;
        p,
        active_parameters=active_growth,
        auxiliary=(PAR=100.0,),
        fixed_tracers=(:N,),
    )
    du_fixed = similar(u0)
    fixed.f(du_fixed, u0, p, 0.0)
    @test iszero(du_fixed[n_index])
    @test du_fixed[p1_index] == du[p1_index]

    p_scalar = [mu0, 2base_bgc.parameters.detritus_remineralization]
    active_scalar = Agate.Runtime.active_parameters(
        base_bgc; maximum_growth_rate=(:P_1,), detritus_remineralization=true
    )
    problem_scalar = Agate.Runtime.ode_problem(
        base_bgc,
        u0,
        (0.0, day);
        p=p_scalar,
        active_parameters=active_scalar,
        auxiliary=(; PAR=100.0),
    )

    du_scalar = similar(u0)
    problem_scalar.f(du_scalar, u0, p_scalar, 0.0)

    expected_scalar = Agate.Runtime.parameterized(
        base_bgc, p_scalar; active_parameters=active_scalar
    )(
        Val(:N), 0, 0, 0, 0.0, u0..., 100.0
    )

    @test du_scalar[n_index] ≈ expected_scalar

    active_matrix = Agate.Runtime.active_parameters(
        base_bgc; maximum_growth_rate=(:P_1,), palatability_matrix=((:Z_1, :P_1),)
    )
    p_matrix = [mu0, 3base_bgc.parameters.palatability_matrix[1, 1]]
    problem_matrix = Agate.Runtime.ode_problem(
        base_bgc,
        u0,
        (0.0, day);
        p=p_matrix,
        active_parameters=active_matrix,
        auxiliary=(; PAR=100.0),
    )

    du_matrix = similar(u0)
    problem_matrix.f(du_matrix, u0, p_matrix, 0.0)

    expected_matrix = Agate.Runtime.parameterized(
        base_bgc, p_matrix; active_parameters=active_matrix
    )(
        Val(:P_1), 0, 0, 0, 0.0, u0..., 100.0
    )

    @test du_matrix[p1_index] ≈ expected_matrix
    @test du_matrix[p1_index] != du[p1_index]

    @test_throws ArgumentError Agate.Runtime.ode_problem(
        base_bgc, u0[1:(end - 1)], (0.0, day); auxiliary=(; PAR=100.0)
    )
end

@testset "ODE problem named initial conditions" begin
    bgc = runtime_npz_growth_fixture()
    state = runtime_npz_test_state()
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
        bgc, runtime_npz_u0(), tspan; p, active_parameters=active, auxiliary
    )
    @test from_names.u0 == from_vector.u0
    @test Agate.Runtime.ode_problem(bgc, named, day; auxiliary).tspan == tspan
    @test Agate.Runtime.ode_problem(bgc, named, (day, 2day); auxiliary).tspan == (day, 2day)
    du_named, du_vector = similar(from_names.u0), similar(from_vector.u0)
    from_names.f(du_named, from_names.u0, from_names.p, 0.0)
    from_vector.f(du_vector, from_vector.u0, from_vector.p, 0.0)
    @test du_named ≈ du_vector

    @test eltype(
        Agate.Runtime.ode_problem(bgc, runtime_npz_test_state(Float32), tspan; auxiliary).u0
    ) === Float32

    rates = biogeochemical_diagnostics(bgc, NPP; tracer=:P_1)
    @test Agate.Runtime.ode_problem(bgc, named, tspan; auxiliary, diagnostics=rates).u0 ==
        [from_vector.u0; 0.0]

    @test_throws ArgumentError Agate.Runtime.ode_problem(bgc, (; N=7.0), tspan)
    @test_throws ArgumentError Agate.Runtime.ode_problem(
        bgc, merge(state, (; unexpected=1.0)), tspan
    )
end

@testset "active parameter selector validation" begin
    base_bgc = runtime_npz_model()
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
    for active in (direct, derived)
        @test active isa Agate.Runtime.ActiveParameterSet
        runtime = Agate.Runtime.parameterized(base_bgc, p; active_parameters=active)
        @test runtime(Val(:P_1), runtime_npz_args()...) ≈
            base_bgc(Val(:P_1), runtime_npz_args()...)
    end

    @test_throws ArgumentError Agate.Runtime.active_parameters(
        base_bgc; palatability_matrix=false
    )
    @test_throws ArgumentError Agate.Runtime.active_parameters(
        base_bgc; maximum_growth_rate=((:P_1, :P_2, :extra),)
    )
    @test_throws ArgumentError Agate.Runtime.active_parameters(
        base_bgc; detritus_remineralization=false
    )
    @test_throws ArgumentError Agate.Runtime.active_parameters(
        base_bgc; not_a_parameter=true
    )
    @test_throws ArgumentError Agate.Runtime.active_parameters(
        base_bgc; maximum_growth_rate=(:P_1, :P_1)
    )
    @test_throws ArgumentError Agate.Runtime.active_parameters(
        base_bgc; palatability_matrix=((:Z_1, :P_1), (:Z_1, :P_1))
    )

    active_growth = Agate.Runtime.active_parameters(base_bgc; maximum_growth_rate=(:P_1,))
    @test_throws ArgumentError Agate.Runtime.parameterized(
        base_bgc, Base.IdentityUnitRange(0:0); active_parameters=active_growth
    )
    @test_throws ArgumentError Agate.Runtime.parameterized(base_bgc, [1.0])
    @test_throws ArgumentError Agate.Runtime.parameterized(
        base_bgc, [1.0, 2.0]; active_parameters=active_growth
    )
    @test_throws ArgumentError Agate.Runtime.parameterized(
        base_bgc, [-1.0]; active_parameters=active_growth
    )

    @test_throws ArgumentError Agate.Runtime.active_parameters(
        base_bgc; maximum_growth_rate=(P_1=true,)
    )
end

@testset "active parameter set" begin
    base_bgc = runtime_npz_model()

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
    named_bgc = runtime_npz_model(;
        plankton_pfts=(; P=(diat=[2.0], dino=[10.0]), Z=(microzoo=[20.0], mesozoo=[100.0]))
    )
    flat_bgc = runtime_npz_model(;
        plankton_pfts=(; P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],))
    )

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

    args = runtime_npz_args()
    named_parameterized = Agate.Runtime.parameterized(
        named_bgc, p; active_parameters=named_active
    )
    flat_parameterized = Agate.Runtime.parameterized(
        flat_bgc, p; active_parameters=flat_active
    )
    @test named_parameterized(Val(:diat_1), args...) ≈
        flat_parameterized(Val(:P_1), args...)

    named_to_flat = (N=:N, D=:D, diat_1=:P_1, dino_1=:P_2, microzoo_1=:Z_1, mesozoo_1=:Z_2)
    reference_state = runtime_npz_test_state()
    function rhs(bgc, active, state_name=identity)
        tracers = Tuple(Agate.Introspection.tracer_names(bgc))
        u0 = [getproperty(reference_state, state_name(tracer)) for tracer in tracers]
        problem = Agate.Runtime.ode_problem(
            bgc, u0, (0.0, day); p, active_parameters=active, auxiliary=(; PAR=100.0)
        )
        du = similar(u0)
        problem.f(du, u0, p, 0.0)
        return Dict(zip(tracers, du))
    end

    named_rhs = rhs(named_bgc, named_active, name -> getproperty(named_to_flat, name))
    flat_rhs = rhs(flat_bgc, flat_active)
    @test all(named_rhs[named] ≈ flat_rhs[flat] for (named, flat) in pairs(named_to_flat))
end
