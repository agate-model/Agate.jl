using Agate.Diagnostics: MortalityLoss, HeterotrophicProduction, GrazingGain, GrazingLoss
using ForwardDiff
using Oceananigans.Biogeochemistry:
    required_biogeochemical_auxiliary_fields, required_biogeochemical_tracers

using Agate.Components: Plankton, Pool
using Agate.Construction: construct
using Agate.Parameters: Parameter, NoDefault, DerivedDefault, InteractionMatrix
using Agate.Processes:
    ModelDefinition,
    Growth,
    Light,
    NutrientResponse,
    Temperature,
    Consumption,
    Grazing,
    Smith,
    Monod,
    Q10,
    HeterotrophicConsumption,
    PreferentialGrazing,
    LinearGrazing,
    Mortality,
    LinearMortality,
    QuadraticMortality,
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
        consumer_temperature_q10=T[2],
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
    laws = ((LinearMortality(), [0.5, 1.0]), (QuadraticMortality(), [0.25, 1 / 3]))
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
            size_structure=[1.0, 2.0],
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
    for (formulation, rate, thermal, q10, hot_losses) in (
        (LinearMortality(), 0.5, Q10(), 2.0, (2.0, 2.0)),
        (QuadraticMortality(), 0.25, Q10(:plankton), [1.0, 2.0], (1.0, 2.0)),
    )
        mortality = Mortality(
            formulation; plankton=:P, factors=(temperature=Temperature(thermal),), products
        )
        parameter_definitions = (
            rate=Parameter(rate),
            share=Parameter(0.25),
            q10=Parameter(q10),
            reference_temperature=Parameter(20.0),
        )
        model = construct(
            ModelDefinition(; components, processes=(; mortality), parameter_definitions)
        )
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
            test_tendencies(model, state, expected; auxiliary=(; temperature))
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
            limit = formulation isa LinearMortality ? loss1 / 2 : 0.0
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
        (:consumer_temperature_q10, [0.0], :positive, "0.0"),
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
        B=nitrogen_plankton([0.8]),
    )
    processes = (
        consume_POM=Consumption(
            HeterotrophicConsumption();
            consumers=:B,
            resources=(:POM_1, :POM_2, :POM_3),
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
    )
    definition = ModelDefinition(; components, processes, parameter_definitions)
    base_overrides = (
        maximum_consumption_rate=[2.0],
        pom_half_saturation=reshape([1.0, 3.0, 7.0], 1, 3),
        substrate_preference_matrix=ones(1, 3),
        bacterial_assimilation=reshape([0.2, 0.4, 0.8], 1, 3),
    )
    bgc = construct(definition; parameter_overrides=base_overrides)

    state = (N=0.0, POM_1=1.0, POM_2=1.0, POM_3=1.0, B_1=1.0)
    expected = (POM_1=-21 / 26, POM_2=-7 / 26, POM_3=-3 / 26, B_1=47 / 130, N=54 / 65)
    t = test_tendencies(bgc, state, expected)
    @test initial_rhs(Agate.Runtime.ode_problem(bgc, state, 1.0)) == collect(values(t))
    @test -(t.POM_1 + t.POM_2 + t.POM_3) < 2.0
    @test isapprox(sum(values(t)), 0.0; atol=1e-14)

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
    derived = ModelDefinition(;
        components,
        processes,
        parameter_definitions=(;
            map(Parameter, base_overrides)...,
            substrate_preference_matrix=Parameter(
                DerivedDefault(InteractionMatrix(preference))
            ),
        ),
    )
    @test model_tendencies(construct(derived), state) == model_tendencies(preferred, state)

    zero_state = (N=0.0, POM_1=0.0, POM_2=0.0, POM_3=0.0, B_1=1.0)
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

@testset "Grazing threshold applies once per consumer" begin
    components = (P=nitrogen_plankton([1.0, 2.0]), Z=nitrogen_plankton([10.0, 20.0]))
    parameters = (
        maximum_rate=Parameter(2.0),
        half_saturation=Parameter(0.5),
        palatability=Parameter([1.0 0.5; 1.0 0.5]),
        assimilation=Parameter(1.0),
        threshold=Parameter([1.0, 1.25]),
    )
    for exponent in (1, 2)
        grazing = Consumption(
            PreferentialGrazing(; switching_exponent=exponent);
            consumers=:Z,
            resources=:P,
            bindings=(minimum_prey=:threshold,),
        )
        definition = ModelDefinition(;
            components, processes=(; grazing), parameter_definitions=parameters
        )
        bgc = construct(definition)
        # Each prey contributes less than one. Together they supply 1.25.
        state = (P_1=0.75, P_2=1.0, Z_1=1.0, Z_2=1.0)
        share = 0.75^exponent / (0.75^exponent + 0.5^exponent)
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
        @test_throws ArgumentError construct(
            definition; parameter_overrides=(threshold=-1.0,)
        )

        # Changing only the second consumer's diet must update its own food totals.
        diet = Agate.Runtime.active_parameters(bgc; palatability=((:Z_2, :P_2),))
        problem = Agate.Runtime.ode_problem(
            bgc, state, 1.0; p=diet.values, active_parameters=diet
        )
        for p in ([1.0], [0.5])
            model = Agate.Runtime.parameterized(bgc, p; active_parameters=diet)
            @test initial_rhs(problem, p) == collect(values(model_tendencies(model, state)))
        end

        active = Agate.Runtime.active_parameters(bgc; threshold=(:Z_1,))
        function gain(m)
            updated = Agate.Runtime.parameterized(bgc, [m]; active_parameters=active)
            return model_tendencies(updated, state).Z_1
        end
        @test gain(0.0) ≈ 2 * 1.25 / 1.75
        @test ForwardDiff.derivative(gain, 0.0) ≈ -1 / 1.75^2
    end
end

@testset "Fixed grazing links follow realized palatability" begin
    components = (P=nitrogen_plankton([1.0, 2.0]), Z=nitrogen_plankton([10.0, 20.0]))
    preference(consumer, resource, shared) =
        consumer.name === :Z_1 ? resource.traits.quality : 0.0
    parameter_definitions = (
        maximum_rate=Parameter(1.0),
        half_saturation=Parameter(1.0),
        quality=Agate.Parameters.ConstructionParameter([1.0, 0.0]; axes=:resource),
        palatability=Parameter(
            DerivedDefault(InteractionMatrix(preference); deps=(:quality,))
        ),
        assimilation=Parameter(1.0),
    )
    function grazing_model(; fixed_links=false, parameter_overrides=(;))
        grazing = Consumption(
            PreferentialGrazing(; switching_exponent=2);
            consumers=:Z,
            resources=:P,
            fixed_links,
        )
        definition = ModelDefinition(;
            components, processes=(; grazing), parameter_definitions
        )
        return construct(definition; parameter_overrides)
    end
    dense = grazing_model()
    fixed = grazing_model(; fixed_links=true)
    state = (P_1=1.0, P_2=1.0, Z_1=1.0, Z_2=1.0)
    @test Agate.Introspection.interaction_matrix(fixed, :palatability) ==
        Agate.Introspection.interaction_matrix(dense, :palatability)
    @test length(Agate.Introspection.realized_rate_records(fixed)) == 1
    @test length(Agate.Introspection.realized_rate_records(dense)) == 4
    @test model_tendencies(fixed, state) == model_tendencies(dense, state)
    overridden = grazing_model(;
        fixed_links=true, parameter_overrides=(palatability=[0.0 0.0; 0.0 1.0],)
    )
    test_tendencies(overridden, state, (P_1=0.0, P_2=-0.5, Z_1=0.0, Z_2=0.5))

    active = Agate.Runtime.active_parameters(
        fixed; palatability=((:Z_1, :P_1), (:Z_2, :P_2))
    )
    problem = Agate.Runtime.ode_problem(
        fixed, state, 1.0; p=active.values, active_parameters=active
    )
    @test all(iszero, initial_rhs(problem, [0.0, 0.0]))
    @test_throws r"reconstruct" initial_rhs(problem, [1.0, 1.0])
    @test_throws r"reconstruct" Agate.Runtime.parameterized(
        fixed, [1.0, 1.0]; active_parameters=active
    )
    traits = Agate.Runtime.active_parameters(fixed; quality=(:P_2,))
    @test_throws r"reconstruct" Agate.Runtime.realize_parameters(traits, [1.0])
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
            LinearGrazing();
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
