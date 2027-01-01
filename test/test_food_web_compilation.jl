using Agate.Diagnostics: MortalityLoss, HeterotrophicProduction, GrazingGain, GrazingLoss
using ForwardDiff
using Oceananigans.Biogeochemistry:
    required_biogeochemical_auxiliary_fields, required_biogeochemical_tracers

using Agate.Components: Plankton, Pool
using Agate.Construction: construct
using Agate.Parameters:
    Parameter, NoDefault, ConstructionParameter, DerivedDefault, InteractionMatrix
using Agate.Runtime: active_parameters, ode_problem, parameterized, realize_parameters
using Agate.Introspection: interaction_matrix, realized_rate_records
using Agate.Processes:
    ModelDefinition,
    Growth,
    Light,
    NutrientResponse,
    Temperature,
    Consumption,
    FluxCoupling,
    Grazing,
    Smith,
    Monod,
    Q10,
    Exponential,
    HeterotrophicConsumption,
    PreferentialGrazing,
    Mortality,
    Linear,
    Quadratic,
    Products,
    participants

function food_web_definition(; grazing=PreferentialGrazing())
    components = (
        N=Pool(:nitrogen),
        D=Pool(:nitrogen),
        POM=Pool(:nitrogen),
        P=nitrogen_plankton([1.0]),
        B=nitrogen_plankton([0.8]),
        M=nitrogen_plankton([2.0]),
        Z=nitrogen_plankton([10.0]),
    )
    plankton_temperature = Temperature(
        Q10(:plankton);
        bindings=(
            q10=:plankton_temperature_q10, reference_temperature=:reference_temperature
        ),
    )
    consumer_temperature = Temperature(
        Q10(:consumer);
        bindings=(
            q10=:consumer_temperature_q10, reference_temperature=:reference_temperature
        ),
    )
    processes = (
        growth_autotrophs=Growth(;
            plankton=(:P, :M),
            reference_resource=:N,
            bindings=(maximum_rate=:maximum_growth_rate,),
            factors=(
                temperature=plankton_temperature,
                nutrients=NutrientResponse(
                    Monod();
                    resource=:N,
                    bindings=(half_saturation=:nutrient_half_saturation,),
                ),
                light=Light(Smith(); driver=:PAR),
            ),
        ),
        consume_POM=Consumption(
            HeterotrophicConsumption();
            consumers=:B,
            resources=:POM,
            bindings=(
                maximum_rate=:maximum_consumption_rate,
                half_saturation=:pom_half_saturation,
                substrate_preference=:substrate_preference_matrix,
                assimilation=:bacterial_assimilation,
            ),
            factors=(temperature=consumer_temperature,),
            unassimilated_products=:D,
        ),
        grazing_living=Consumption(
            grazing;
            consumers=(:M, :Z),
            resources=(:P, :B),
            bindings=(
                maximum_rate=:maximum_predation_rate,
                half_saturation=:holling_half_saturation,
                palatability=:living_palatability_matrix,
                assimilation=:living_assimilation_matrix,
            ),
            factors=(temperature=consumer_temperature,),
            unassimilated_products=:D,
        ),
    )
    no_default() = Parameter(NoDefault())
    parameter_definitions = (
        maximum_growth_rate=no_default(),
        alpha=no_default(),
        nutrient_half_saturation=no_default(),
        plankton_temperature_q10=no_default(),
        consumer_temperature_q10=no_default(),
        reference_temperature=no_default(),
        maximum_consumption_rate=no_default(),
        pom_half_saturation=no_default(),
        substrate_preference_matrix=no_default(),
        bacterial_assimilation=no_default(),
        maximum_predation_rate=no_default(),
        holling_half_saturation=no_default(),
        living_palatability_matrix=no_default(),
        living_assimilation_matrix=no_default(),
    )
    return ModelDefinition(; components, processes, parameter_definitions)
end

function food_web_parameter_overrides(::Type{T}=Float64) where {T<:Real}
    return (
        maximum_growth_rate=T[2e-5, 1.4e-5],
        alpha=T[2e-6, 1.6e-6],
        nutrient_half_saturation=T[0.2, 0.3],
        plankton_temperature_q10=T[2, 2],
        consumer_temperature_q10=T[2, 2, 2],
        reference_temperature=T(20),
        maximum_consumption_rate=T[1.5e-5],
        pom_half_saturation=reshape(T[0.15], 1, 1),
        substrate_preference_matrix=reshape(T[1.0], 1, 1),
        bacterial_assimilation=reshape(T[0.65], 1, 1),
        maximum_predation_rate=T[6e-5, 9e-5],
        holling_half_saturation=T[0.12, 0.18],
        living_palatability_matrix=T[0.6 0.8; 0.7 0.9],
        living_assimilation_matrix=T[0.4 0.5; 0.35 0.45],
    )
end

function food_web_state(bgc, state::NamedTuple)
    tracers = required_biogeochemical_tracers(bgc)
    return NamedTuple{tracers}(map(tracer -> get(state, tracer, 0.0), tracers))
end

function food_web_args(bgc, state::NamedTuple; PAR=0.0, temperature=20.0)
    inputs = model_inputs(bgc, food_web_state(bgc, state); auxiliary=(; PAR, temperature))
    return (0.0, 0.0, 0.0, 0.0, inputs...)
end

@testset "Mortality product fractions by plankton class" begin
    laws = ((Linear(), [0.5, 1.0]), (Quadratic(), [0.25, 1 / 3]))
    for (law, rate) in laws,
        destinations in ((solid=:PON, dissolved=:DON), (dissolved=:DON, solid=:PON))

        family = TestMortalityFamily(law, destinations)
        default = construct(family; parameter_overrides=(; rate))
        test_tendencies(default, mortality_state(), (PON=4.0, DON=0.0))
        for (share, pon, don) in (
            ((P_2=0.75, P_1=0.25), (0.25, 2.25), (0.75, 0.75)),
            ((P_1=0.0, P_2=1.0), (0.0, 3.0), (1.0, 0.0)),
            ((P_1=1.0, P_2=0.0), (1.0, 0.0), (0.0, 3.0)),
        )
            model = construct(family; parameter_overrides=(; rate, share))
            # Isolate each class before checking their combined nitrogen budget.
            for (a, b) in ((1, 0), (0, 1), (1, 1))
                state = mortality_state(2.0a, 3.0b)
                t = model_tendencies(model, state)
                @test (t.P_1, t.P_2) == (-a, -3b)
                @test (t.PON, t.DON) == (a * pon[1] + b * pon[2], a * don[1] + b * don[2])
                @test iszero(sum(values(t)))
                @test diagnostic_at(model, state, MortalityLoss) ==
                    (MortalityLoss_P_1=1.0a, MortalityLoss_P_2=3.0b)
            end
        end
    end
end

@testset "Temperature-dependent mortality and product routing" begin
    components = (
        P=Plankton(;
            states=(nitrogen=:nitrogen, chlorophyll=nothing),
            reference_state=:nitrogen,
            count=2,
        ),
        DON=Pool(:nitrogen),
        PON=Pool(:nitrogen),
    )
    state = (
        DON=0.0,
        PON=0.0,
        P_1_nitrogen=2.0,
        P_2_nitrogen=2.0,
        P_1_chlorophyll=0.5,
        P_2_chlorophyll=0.5,
    )
    products = Products((dissolved=:DON, particulate=:PON); fractions=(dissolved=:share,))
    doubling_slope = log(2) / 10
    for (formulation, rate, thermal, coefficient, hot_losses) in (
        (Linear(), 0.5, Q10(), (q10=Parameter(2.0),), (2.0, 2.0)),
        (Quadratic(), 0.25, Q10(:plankton), (q10=Parameter([1.0, 2.0]),), (1.0, 2.0)),
        (Linear(), 0.5, Exponential(), (slope=Parameter(doubling_slope),), (2.0, 2.0)),
        (
            Quadratic(),
            0.25,
            Exponential(:plankton),
            (slope=Parameter([0.0, -doubling_slope]),),
            (1.0, 0.5),
        ),
    )
        mortality = Mortality(
            formulation; plankton=:P, factors=(temperature=Temperature(thermal),), products
        )
        parameter_definitions = (;
            rate=Parameter(rate),
            share=Parameter(0.25),
            coefficient...,
            reference_temperature=Parameter(20.0),
        )
        model = construct(
            ModelDefinition(; components, processes=(; mortality), parameter_definitions)
        )
        @test Agate.Components.component_entities(model, :P) == (:P_1, :P_2)
        @test required_biogeochemical_auxiliary_fields(model) == (:temperature,)
        for (temperature, (loss1, loss2)) in ((20.0, (1.0, 1.0)), (30.0, hot_losses))
            expected = (
                P_1_nitrogen=-loss1,
                P_2_nitrogen=-loss2,
                P_1_chlorophyll=-loss1 / 4,
                P_2_chlorophyll=-loss2 / 4,
                DON=(loss1 + loss2) / 4,
                PON=3 * (loss1 + loss2) / 4,
            )
            # Check the full loss and product budget, including non-elemental states.
            tendencies = test_tendencies(model, state, expected; auxiliary=(; temperature))
            problem = ode_problem(model, state, 1.0; auxiliary=(; temperature))
            @test initial_rhs(problem) ≈ collect(values(tendencies))
            @test values(
                diagnostic_at(
                    model, state, Mortality; tracer=:P_1, auxiliary=(; temperature)
                ),
            ) == values(
                diagnostic_at(
                    model,
                    state,
                    :mortality;
                    tracer=(:P_1_nitrogen, :P_1_chlorophyll),
                    auxiliary=(; temperature),
                ),
            )
            losses = diagnostic_at(
                model, state, MortalityLoss; tracer=:P_1, auxiliary=(; temperature)
            )
            @test keys(losses) == (:MortalityLoss_P_1_nitrogen,)
            @test only(losses) ≈ loss1
            absent = merge(state, (P_1_nitrogen=0.0,))
            limit = formulation isa Linear ? loss1 / 2 : 0.0
            for (s, expected) in ((state, loss1 / 2), (absent, limit))
                @test only(
                    diagnostic_at(
                        model,
                        s,
                        MortalityLoss;
                        tracer=:P_1,
                        specific=true,
                        auxiliary=(; temperature),
                    ),
                ) ≈ expected
            end
        end
    end
end

@testset "POM, bacteria, mixotrophy, and reusable factors" begin
    definition = food_web_definition()
    valid = food_web_parameter_overrides()
    for (name, value, domain, shown) in (
        (:maximum_growth_rate, [NaN, 1.4e-5], :nonnegative, "NaN"),
        (:maximum_growth_rate, [-1.0, 1.4e-5], :nonnegative, "-1.0"),
        (:reference_temperature, Inf, :finite, "Inf"),
        (:plankton_temperature_q10, [0.0, 2.0], :positive, "0.0"),
        (:consumer_temperature_q10, [0.0, 2.0, 2.0], :positive, "0.0"),
        (:living_palatability_matrix, [NaN 0.8; 0.7 0.9], :nonnegative, "NaN"),
        (:living_assimilation_matrix, [-0.1 0.5; 0.35 0.45], :unit_interval, "-0.1"),
        (:living_assimilation_matrix, [1.1 0.5; 0.35 0.45], :unit_interval, "1.1"),
    )
        overrides = merge(valid, NamedTuple{(name,)}((value,)))
        message = argument_error_message(
            () -> construct(definition; parameter_overrides=overrides)
        )
        @test all(
            occursin(fragment, message) for
            fragment in ("process :", "parameter :$name", "domain :$domain", shown)
        )
    end

    bgc = construct(definition; parameter_overrides=valid)

    @test participants(definition.processes.consume_POM) ==
        (consumer=(:B,), resource=(:POM,))
    @test participants(definition.processes.grazing_living).resource == (:P, :B)
    @test :M ∈ participants(definition.processes.growth_autotrophs).plankton
    @test :M ∈ participants(definition.processes.grazing_living).consumer
    @test required_biogeochemical_auxiliary_fields(bgc) == (:PAR, :temperature)
    state = (N=5.0, D=0.1, POM=0.5, P_1=0.05, B_1=0.03, M_1=0.02, Z_1=0.04)
    auxiliary = (PAR=100.0, temperature=25.0)
    thermal = diagnostic_at(bgc, state, Temperature; tracer=:P_1, auxiliary)
    @test only(thermal) ≈ sqrt(2.0)
    @test_throws "growth factors" Agate.Diagnostics.biogeochemical_diagnostics(
        bgc, Temperature; tracer=:B
    )
    @test :Consumption_POM in keys(diagnostic_at(bgc, state, Consumption; auxiliary))
    @test :Grazing_POM ∉ keys(diagnostic_at(bgc, state, Grazing; auxiliary))
    tendencies = values(model_tendencies(bgc, state; auxiliary))
    @test isapprox(sum(tendencies), 0; atol=10 * eps(sum(abs, tendencies)))

    # Both grazers eat both prey. Change only Z's Q10, then cool the same box.
    active = active_parameters(bgc; consumer_temperature_q10=(:Z_1,))
    forcing = (PAR=100.0, temperature=t -> 30.0 - 20t)
    problem = ode_problem(
        bgc, state, 1.0; p=active.values, active_parameters=active, auxiliary=forcing
    )
    z = Agate.Introspection.tracer_indices(bgc).Z_1
    prey = 0.7 * state.P_1 + 0.9 * state.B_1
    retained = 0.35 * 0.7 * state.P_1 + 0.45 * 0.9 * state.B_1
    gain = 9e-5 * state.Z_1 * retained / (0.18 + prey)
    du = similar(problem.u0)
    for (t, p, factor) in
        ((0.0, active.values, 2.0), (0.0, [3.0], 3.0), (1.0, [3.0], 1 / 3))
        problem.f(du, problem.u0, p, t)
        @test du[z] ≈ factor * gain
        updated = parameterized(bgc, p; active_parameters=active)
        inputs = (PAR=forcing.PAR, temperature=forcing.temperature(t))
        @test du ≈ collect(values(model_tendencies(updated, state; auxiliary=inputs)))
    end

    # Without POM, only unassimilated prey from M and Z contribute to D.
    updated = parameterized(bgc, [3.0]; active_parameters=active)
    for (p, b) in ((0.05, 0.03), (0.0, 0.03), (0.0, 0.0))
        cell = (P_1=p, B_1=b, M_1=1.0, Z_1=1.0)
        m_waste = 2 * 6e-5 * (0.6 * 0.6 * p + 0.5 * 0.8 * b) / (0.12 + 0.6 * p + 0.8 * b)
        z_waste = 3 * 9e-5 * (0.65 * 0.7 * p + 0.55 * 0.9 * b) / (0.18 + 0.7 * p + 0.9 * b)
        args = food_web_args(updated, cell; temperature=30.0)
        @test updated(Val(:D), args...) ≈ m_waste + z_waste
    end

    consumption_state = (POM=0.5, B_1=0.03)
    consumption20 = bgc(
        Val(:POM), food_web_args(bgc, consumption_state; temperature=20.0)...
    )
    consumption30 = bgc(
        Val(:POM), food_web_args(bgc, consumption_state; temperature=30.0)...
    )
    @test process_compiler_isapprox(consumption30, 2 * consumption20)
    direct_consumption20 = -1.5e-5 * 0.03 * 0.5 / (0.15 + 0.5)
    @test process_compiler_isapprox(consumption20, direct_consumption20)
    auxiliary = (PAR=0.0, temperature=20.0)
    assimilation = only(valid.bacterial_assimilation)
    input = food_web_state(bgc, consumption_state)
    @test only(diagnostic_at(bgc, input, HeterotrophicProduction; tracer=:B, auxiliary)) ≈
        -direct_consumption20 * assimilation
    for s in (consumption_state, (POM=0.0, B_1=0.03), (POM=0.5, B_1=0.0))
        input = food_web_state(bgc, s)
        specific = diagnostic_at(
            bgc, input, :consume_POM; tracer=(:POM, :B_1), specific=true, auxiliary
        )
        @test specific.consume_POM_POM_specific ≈ -1.5e-5 * s.B_1 / (0.15 + s.POM)
        @test specific.consume_POM_B_1_specific ≈
            assimilation * 1.5e-5 * s.POM / (0.15 + s.POM)
    end

    growth_state = (N=5.0, P_1=0.05)
    growth20 = bgc(
        Val(:P_1), food_web_args(bgc, growth_state; PAR=100.0, temperature=20.0)...
    )
    growth30 = bgc(
        Val(:P_1), food_web_args(bgc, growth_state; PAR=100.0, temperature=30.0)...
    )
    @test process_compiler_isapprox(growth30, 2 * growth20)
    # Independent Smith light and Monod nutrient responses at the reference temperature.
    light = 2e-6 * 100.0
    direct_growth20 = 0.05 * 2e-5 * light / hypot(2e-5, light) * 5.0 / (0.2 + 5.0)
    @test process_compiler_isapprox(growth20, direct_growth20)

    derivative = ForwardDiff.derivative(0.5) do pom
        dynamic_state = (POM=pom, B_1=0.03)
        bgc(Val(:POM), food_web_args(bgc, dynamic_state; temperature=25.0)...)
    end
    @test derivative ≈ -1.5e-5 * 0.03 * sqrt(2.0) * 0.15 / (0.15 + 0.5)^2
end

@testset "Multi-resource heterotrophs share capacity across substrates" begin
    components = (
        N=Pool(:nitrogen),
        POM_1=Pool(:nitrogen),
        POM_2=Pool(:nitrogen),
        POM_3=Pool(:nitrogen),
        O2=Pool(:oxygen),
        B=nitrogen_plankton([0.8]),
    )
    processes = (
        consume_POM=Consumption(
            HeterotrophicConsumption();
            consumers=:B,
            resources=(:POM_1, :POM_2, :POM_3),
            couplings=(POM_2=FluxCoupling(losses=(O2=:oxygen_per_nitrogen,)),),
            bindings=(
                maximum_rate=:maximum_consumption_rate,
                half_saturation=:pom_half_saturation,
                substrate_preference=:substrate_preference_matrix,
                assimilation=:bacterial_assimilation,
            ),
            unassimilated_products=:N,
        ),
    )
    parameter_definitions = (
        maximum_consumption_rate=Parameter(NoDefault()),
        pom_half_saturation=Parameter(NoDefault()),
        substrate_preference_matrix=Parameter(NoDefault()),
        bacterial_assimilation=Parameter(NoDefault()),
        oxygen_per_nitrogen=Parameter(NoDefault()),
    )
    definition = ModelDefinition(; components, processes, parameter_definitions)
    base_overrides = (
        maximum_consumption_rate=[2.0],
        pom_half_saturation=reshape([1.0, 3.0, 7.0], 1, 3),
        substrate_preference_matrix=ones(1, 3),
        bacterial_assimilation=reshape([0.2, 0.4, 0.8], 1, 3),
        oxygen_per_nitrogen=2.0,
    )
    bgc = construct(definition; parameter_overrides=base_overrides)

    state = (N=0.0, POM_1=1.0, POM_2=1.0, POM_3=1.0, O2=1.0, B_1=1.0)
    expected = (POM_1=-21 / 26, POM_2=-7 / 26, POM_3=-3 / 26, B_1=47 / 130, N=54 / 65)
    t = test_tendencies(bgc, state, expected)
    @test initial_rhs(ode_problem(bgc, state, 1.0)) ≈ collect(values(t))
    @test -(t.POM_1 + t.POM_2 + t.POM_3) < 2.0
    @test isapprox(t.POM_1 + t.POM_2 + t.POM_3 + t.B_1 + t.N, 0.0; atol=1e-14)
    @test t.O2 ≈ 2 * t.POM_2

    preferred = construct(
        definition;
        parameter_overrides=merge(
            base_overrides, (substrate_preference_matrix=reshape([1.0, 3.0, 7.0], 1, 3),)
        ),
    )
    test_tendencies(preferred, state, (POM_1=-0.5, POM_2=-0.5, POM_3=-0.5))

    function preference(consumer, resource, shared)
        @test consumer.pft === :B && consumer.diameter == 0.8
        @test isnothing(resource.pft) && isnothing(resource.diameter)
        return (POM_1=1.0, POM_2=3.0, POM_3=7.0)[resource.name]
    end
    preferences = Parameter(DerivedDefault(InteractionMatrix(preference)))
    inputs = (; map(Parameter, base_overrides)..., substrate_preference_matrix=preferences)
    derived = ModelDefinition(; components, processes, parameter_definitions=inputs)
    @test model_tendencies(construct(derived), state) == model_tendencies(preferred, state)

    zero_state = (N=0.0, POM_1=0.0, POM_2=0.0, POM_3=0.0, O2=1.0, B_1=1.0)
    @test all(iszero, values(model_tendencies(bgc, zero_state)))
end

@testset "Preferential grazing shares consumer capacity across prey" begin
    function grazing_model(formulation; half_saturation=1.0)
        overrides = merge(
            food_web_parameter_overrides(),
            (
                maximum_predation_rate=[0.0, 1.0],
                holling_half_saturation=fill(half_saturation, 2),
                living_palatability_matrix=[0.0 0.0; 0.8 0.8],
                living_assimilation_matrix=ones(2, 2),
            ),
        )
        return construct(
            food_web_definition(; grazing=formulation); parameter_overrides=overrides
        )
    end
    prey_losses =
        (model, p, b) -> begin
            args = food_web_args(model, (P_1=p, B_1=b, Z_1=1.0))
            return (-model(Val(:P_1), args...), -model(Val(:B_1), args...))
        end

    expected_total = 0.8 / (1.0 + 0.8)
    proportional = grazing_model(PreferentialGrazing())
    @test sum(prey_losses(proportional, 1.0, 0.0)) ≈ expected_total
    @test sum(prey_losses(proportional, 0.5, 0.5)) ≈ expected_total

    switching = grazing_model(PreferentialGrazing(; switching_exponent=2))
    switched = prey_losses(switching, 0.75, 0.25)
    @test sum(switched) ≈ expected_total
    @test switched[1] / switched[2] ≈ 9.0

    zero_proportional = grazing_model(PreferentialGrazing(); half_saturation=0.0)
    zero_switching = grazing_model(
        PreferentialGrazing(; switching_exponent=2); half_saturation=0.0
    )
    @test prey_losses(zero_proportional, 0.0, 0.0) == (0.0, 0.0)
    @test prey_losses(zero_switching, 0.0, 0.0) == (0.0, 0.0)

    for (model, other_prey_limit, no_prey_limit) in (
        (proportional, 0.8 / 1.8, 0.8),
        (switching, 0.0, 0.8),
        (zero_proportional, 1.0, NaN),
        (zero_switching, 0.0, NaN),
    )
        auxiliary = (PAR=0.0, temperature=20.0)
        for (p, b, expected) in (
            (0.0, 1.0, other_prey_limit),
            (0.0, 0.0, no_prey_limit),
            (0.75, 0.25, first(prey_losses(model, 0.75, 0.25)) / 0.75),
        )
            input = food_web_state(model, (P_1=p, B_1=b, Z_1=1.0))
            actual = only(
                diagnostic_at(
                    model, input, GrazingLoss; tracer=:P_1, specific=true, auxiliary
                ),
            )
            @test (isnan(expected) ? isnan(actual) : actual ≈ expected)
        end
        input = food_web_state(model, (P_1=0.75, B_1=0.25, Z_1=0.0))
        @test only(
            diagnostic_at(model, input, GrazingGain; tracer=:Z_1, specific=true, auxiliary)
        ) ≈ sum(prey_losses(model, 0.75, 0.25))
    end
end

@testset "Consumer diets and feeding thresholds" begin
    components = (P=nitrogen_plankton([1.0, 2.0]), Z=nitrogen_plankton([10.0, 20.0]))
    preference(consumer, resource, shared) =
        consumer.name === :Z_1 ? resource.traits.quality : 0.0
    diet = DerivedDefault(InteractionMatrix(preference); deps=(:quality,))
    parameter_definitions = (
        maximum_rate=Parameter(2.0),
        half_saturation=Parameter(0.5),
        assimilation=Parameter(1.0),
        threshold=Parameter(0.0),
        palatability=Parameter(diet),
        quality=ConstructionParameter([1.0, 0.0]; axes=:resource),
    )
    function grazing_model(exponent; fixed_links=false, overrides...)
        grazing = Consumption(
            PreferentialGrazing(; switching_exponent=exponent);
            consumers=:Z,
            resources=:P,
            bindings=(minimum_prey=:threshold,),
            fixed_links,
        )
        definition = ModelDefinition(;
            components, processes=(; grazing), parameter_definitions
        )
        return construct(definition; parameter_overrides=(; overrides...))
    end

    @testset "Threshold on total food, exponent $exponent" for exponent in (1, 2)
        bgc = grazing_model(
            exponent; threshold=[1.0, 1.25], palatability=[1.0 0.5; 1.0 0.5]
        )
        # Each prey contributes less than one. Together they supply 1.25.
        state = (P_1=0.75, P_2=1.0, Z_1=1.0, Z_2=1.0)
        share = exponent == 1 ? 3 / 5 : 9 / 13
        test_tendencies(
            bgc, state, (P_1=-2share / 3, P_2=-2(1 - share) / 3, Z_1=2 / 3, Z_2=0.0)
        )
        for (role, tracer, expected) in
            ((GrazingLoss, :P_1, 2share / (3 * 0.75)), (GrazingGain, :Z_1, 2 / 3))
            @test only(diagnostic_at(bgc, state, role; tracer, specific=true)) ≈ expected
        end
        for p in (0.0, 0.5)
            @test all(iszero, values(model_tendencies(bgc, (; state..., P_1=p))))
        end
        empty_food = (; state..., P_1=0.0, P_2=0.0)
        @test iszero(
            only(diagnostic_at(bgc, empty_food, GrazingLoss; tracer=:P_1, specific=true))
        )

        # Change only the second diet and compare box and per-tracer evaluation.
        active = active_parameters(bgc; palatability=((:Z_2, :P_2),))
        problem = ode_problem(bgc, state, 1.0; p=active.values, active_parameters=active)
        for p in ([1.0], [0.5])
            updated = parameterized(bgc, p; active_parameters=active)
            @test initial_rhs(problem, p) ≈
                collect(values(model_tendencies(updated, state)))
        end
        threshold = active_parameters(bgc; threshold=(:Z_1,))
        gain(m) =
            model_tendencies(parameterized(bgc, [m]; active_parameters=threshold), state).Z_1
        @test gain(0.0) ≈ 2 * 1.25 / 1.75
        @test ForwardDiff.derivative(gain, 0.0) ≈ -1 / 1.75^2
    end
    @test_throws ArgumentError grazing_model(1; threshold=-1.0)

    @testset "Fixed links follow realized palatability" begin
        dense = grazing_model(2)
        fixed = grazing_model(2; fixed_links=true)
        state = (P_1=0.5, P_2=0.5, Z_1=1.0, Z_2=1.0)
        @test interaction_matrix(fixed, :palatability) ==
            interaction_matrix(dense, :palatability)
        records = realized_rate_records(fixed, :grazing)
        links = Set((r.participants.consumer, r.participants.resource) for r in records)
        @test links == Set([(:Z_1, :P_1)])
        baseline = model_tendencies(dense, state)
        @test model_tendencies(fixed, state) == baseline
        rebuilt = grazing_model(2; fixed_links=true, palatability=[0.0 0.0; 0.0 1.0])
        expected = test_tendencies(rebuilt, state, (P_1=0.0, P_2=-1.0, Z_1=0.0, Z_2=1.0))
        active = active_parameters(fixed; palatability=((:Z_1, :P_1), (:Z_2, :P_2)))
        problem = ode_problem(fixed, state, 1.0; p=active.values, active_parameters=active)
        @test all(iszero, initial_rhs(problem, [0.0, 0.0]))
        @test initial_rhs(problem) ≈ collect(values(baseline))
        switched = [0.0, 1.0]
        @test_throws ArgumentError initial_rhs(problem, switched)
        @test_throws ArgumentError parameterized(fixed, switched; active_parameters=active)
        updated = parameterized(dense, switched; active_parameters=active)
        @test model_tendencies(updated, state) == expected
        traits = active_parameters(fixed; quality=(:P_2,))
        @test_throws ArgumentError realize_parameters(traits, [1.0])
    end
end

@testset "Linear grazing is exact mass action" begin
    components = (
        P=nitrogen_plankton([1.0]),
        B=nitrogen_plankton([0.8]),
        Z=nitrogen_plankton([10.0]),
        D=Pool(:nitrogen),
    )
    processes = (
        grazing=Consumption(
            Linear();
            consumers=:Z,
            resources=(:P, :B),
            bindings=(
                rate=:grazing_rate, palatability=:palatability, assimilation=:assimilation
            ),
            unassimilated_products=:D,
        ),
    )
    parameter_definitions = (
        grazing_rate=Parameter(0.25),
        palatability=Parameter([0.8 0.5]),
        assimilation=Parameter([0.7 0.6]),
    )
    model = construct(
        Agate.Processes.ModelDefinition(; components, processes, parameter_definitions)
    )
    state = (P_1=2.0, B_1=4.0, Z_1=3.0, D=0.0)
    p_loss, b_loss = 0.25 * 0.8 * 2.0 * 3.0, 0.25 * 0.5 * 4.0 * 3.0
    expected = (
        P_1=-p_loss,
        B_1=-b_loss,
        Z_1=0.7 * p_loss + 0.6 * b_loss,
        D=0.3 * p_loss + 0.4 * b_loss,
    )
    test_tendencies(model, state, expected)
    for p in (2.0, 0.0)
        input = food_web_state(model, (P_1=p, B_1=4.0, Z_1=3.0))
        @test only(diagnostic_at(model, input, GrazingLoss; tracer=:P_1, specific=true)) ≈
            0.25 * 0.8 * 3.0
        @test only(diagnostic_at(model, input, GrazingGain; tracer=:Z_1, specific=true)) ≈
            0.25 * (0.8 * 0.7 * p + 0.5 * 0.6 * 4.0)
        @test only(
            diagnostic_at(model, input, GrazingLoss; tracer=:P_1, normalize_by=:Z_1)
        ) ≈ 0.25 * 0.8 * p
        @test_throws ArgumentError diagnostic_at(
            model, input, GrazingGain; tracer=:Z_1, normalize_by=:P_1
        )
    end
end
