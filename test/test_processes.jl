using Test
using ForwardDiff
using Enzyme
using Agate.Construction: construct
using Agate.Introspection: auxiliary_field_names
using Agate.Components: Plankton, Pool, PlanktonStateRef
using Agate.Parameters: ConstantDefault, DerivedDefault, ConstructionParameter, Parameter
using Agate.Processes:
    AbstractFactor,
    AbstractFormulation,
    FactorizedGrowth,
    Smith,
    Geider,
    ExponentialSaturation,
    LinearInhibition,
    LinearSaturation,
    Monod,
    Wroblewski1977,
    Parker1993,
    NormalizedDroop,
    QuotaRegulatedMonod,
    Liebig,
    FrankTNorm,
    Q10,
    Growth,
    Light,
    NutrientLimitation,
    Temperature,
    Threshold,
    NutrientResponse,
    QuotaResponse,
    NutrientUptake,
    Consumption,
    Mortality,
    Loss,
    ParticleScavenging,
    Products,
    CoupledProduct,
    FluxCoupling,
    ModelDefinition,
    formulation,
    HeterotrophicConsumption,
    Linear,
    Quadratic,
    participants,
    PreferentialGrazing,
    parameter_requirements,
    FactorPlanktonState,
    FactorProcessRequirement

import Agate.Processes: factor_inputs, factor_subfactors

struct ExternalTestFormulation <: AbstractFormulation end

struct MultiDriverTestFactor{F<:AbstractFormulation} <: AbstractFactor
    formulation::F
    state_plankton::Symbol
    bindings::NamedTuple
end
function MultiDriverTestFactor(formulation; state_plankton=:P)
    return MultiDriverTestFactor(formulation, state_plankton, (scale=:environment_scale,))
end
Agate.Processes.authored_parameter_bindings(factor::MultiDriverTestFactor) = factor.bindings
function Agate.Processes.parameter_requirements(::ExternalTestFormulation)
    return (Agate.Processes.ParameterRequirement(:scale; domain=:positive),)
end
function factor_inputs(factor::MultiDriverTestFactor)
    return (
        Agate.Processes.FactorDriver(:wind),
        Agate.Processes.FactorDriver(:temperature),
        Agate.Processes.FactorComponent(:P),
        FactorPlanktonState(PlanktonStateRef(factor.state_plankton, :nitrogen)),
    )
end
function Agate.Processes.factor_value(
    ::ExternalTestFormulation, wind, temperature, biomass, state, scale
)
    return scale * (wind + 2temperature + 2biomass + state)
end

# Custom nested factors exercise the same compilation and diagnostic contracts as built-ins.
struct ExternalCompositeFormulation <: AbstractFormulation end
struct MissingProcessRequirementFactor <: AbstractFactor end
function factor_inputs(::MissingProcessRequirementFactor)
    return (FactorProcessRequirement(:unavailable_rate),)
end
struct ExternalCompositeFactor <: AbstractFactor
    formulation::ExternalCompositeFormulation
    factors::NamedTuple
    bindings::NamedTuple
end
Agate.Processes.authored_parameter_bindings(f::ExternalCompositeFactor) = f.bindings
function factor_inputs(::ExternalCompositeFactor)
    return (Agate.Processes.FactorDriver(:PAR), FactorProcessRequirement(:maximum_rate))
end
factor_subfactors(f::ExternalCompositeFactor) = f.factors
function Agate.Processes.parameter_requirements(::ExternalCompositeFormulation)
    return (
        Agate.Processes.ParameterRequirement(
            :minimum_scale, (:plankton,); domain=:positive
        ),
        Agate.Processes.ParameterRequirement(
            :maximum_scale, (:plankton,); domain=:positive
        ),
    )
end
function Agate.Processes.parameter_order_constraints(::ExternalCompositeFormulation)
    return (:minimum_scale => :maximum_scale,)
end
function Agate.Processes.factor_value(
    ::ExternalCompositeFormulation, light, maximum_rate, responses, low, high
)
    return (low + (high - low) * light / (maximum_rate + light)) * only(responses)
end

# External formulations use the same compiled wrappers as Agate's built-in responses.
struct TestPhotoinhibition <: AbstractFormulation end
function Agate.Processes.parameter_requirements(::TestPhotoinhibition)
    return (Agate.Processes.ParameterRequirement(:optimum, (:plankton,); domain=:positive),)
end
function Agate.Processes.factor_value(::TestPhotoinhibition, irradiance, optimum)
    return (irradiance / optimum) * exp(1 - irradiance / optimum)
end

struct TestPeakedTemperature <: AbstractFormulation end
function Agate.Processes.parameter_requirements(::TestPeakedTemperature)
    return (
        Agate.Processes.ParameterRequirement(:minimum, (:plankton,)),
        Agate.Processes.ParameterRequirement(:maximum, (:plankton,)),
    )
end
function Agate.Processes.parameter_order_constraints(::TestPeakedTemperature)
    return (:minimum => :maximum,)
end
function Agate.Processes.factor_value(::TestPeakedTemperature, T, minimum, maximum)
    minimum < T < maximum || return zero(T)
    return 4 * (T - minimum) * (maximum - T) / (maximum - minimum)^2
end

@testset "Process authoring and construction" begin
    @test Agate.ModelDefinition === ModelDefinition

    light = Light(Smith(); driver=:PAR)
    response = NutrientResponse(Monod(); resource=:N)
    inhibited = NutrientResponse(Wroblewski1977(); resource=:N, inhibitor=:A)
    parker = NutrientResponse(Parker1993(); resource=:N, inhibitor=:A)
    growth = Growth(;
        plankton=:P, reference_resource=:N, factors=(light=light, nutrients=response)
    )
    @test formulation(light) isa Smith
    @test only(parameter_requirements(light)).name === :alpha
    @test last(factor_inputs(light)).requirement_name === :maximum_rate
    @test last(factor_inputs(Light(Geider(); driver=:PAR))).requirement_name ===
        :maximum_rate
    @test formulation(response) isa Monod
    @test formulation(inhibited) isa Wroblewski1977
    @test formulation(parker) isa Parker1993
    @test map(input -> input.component, factor_inputs(parker)) == (:N, :A)
    @test Agate.Processes.factor_value(Parker1993(), 0.5, 0.25, 0.5, 0.25) ≈ 0.25
    @test formulation(Light(ExponentialSaturation(); driver=:PAR)) isa ExponentialSaturation
    @test formulation(Light(Monod(); driver=:PAR)) isa Monod

    @test participants(growth) == (plankton=(:P,), resource=(:N,))

    grazing = Consumption(
        PreferentialGrazing(); consumers=:Z, resources=(:P, :B), unassimilated_products=:D
    )
    @test participants(grazing) == (consumer=(:Z,), resource=(:P, :B))

    shared_components = (
        P=nitrogen_plankton([1.0]), Z=nitrogen_plankton([10.0]), N=Pool(:nitrogen)
    )
    light_growth(group) = Growth(;
        plankton=group,
        reference_resource=:N,
        bindings=(maximum_rate=:rate,),
        factors=(light=Light(Smith(); driver=:PAR, bindings=(alpha=:slope,)),),
    )
    shared_driver = ModelDefinition(;
        components=shared_components,
        processes=(growth_Z=light_growth(:Z), growth_P=light_growth(:P)),
        parameter_definitions=(rate=Parameter(1.0), slope=Parameter(0.01)),
    )
    for plankton_pfts in (nothing, (Z=0,))
        @test auxiliary_field_names(construct(shared_driver; plankton_pfts)) == [:PAR]
    end

    multi_driver_definition = np_growth_definition(
        1.0;
        diameter=1.0,
        factors=(environment=MultiDriverTestFactor(ExternalTestFormulation()),),
        factor_parameters=(environment_scale=Parameter(0.5),),
    )
    multi_driver_bgc = construct(multi_driver_definition)
    @test auxiliary_field_names(multi_driver_bgc) == [:temperature, :wind]
    test_tendencies(
        multi_driver_bgc,
        (P_1=1.0, N=2.0),
        (P_1=5.0, N=-5.0);
        auxiliary=(wind=3.0, temperature=2.0),
    )

    @testset "Custom Light and Temperature formulations" begin
        light = Light(
            TestPhotoinhibition(); driver=:PAR, bindings=(; optimum=:light_optimum)
        )
        temperature = Temperature(
            TestPeakedTemperature(); bindings=(; minimum=:cold_limit, maximum=:warm_limit)
        )
        @test Agate.Processes.parameter_order_constraints(temperature) ==
            (:minimum => :maximum,)
        component_input = only(
            factor_inputs(Temperature(TestPeakedTemperature(); component=:T))
        )
        @test component_input.component === :T

        definition = ModelDefinition(;
            components=multi_driver_definition.components,
            processes=(;
                growth=Growth(;
                    plankton=:P, reference_resource=:N, factors=(; light, temperature)
                ),
            ),
            parameter_definitions=(;
                maximum_rate=Parameter(0.8),
                light_optimum=Parameter(100.0),
                cold_limit=Parameter(10.0),
                warm_limit=Parameter(30.0),
            ),
        )
        bgc = construct(definition)
        state, auxiliary = (; N=4.0, P_1=0.1), (; PAR=50.0, temperature=25.0)
        light_response = 0.5exp(0.5)
        @test only(diagnostic_at(bgc, state, Light; auxiliary)) ≈ light_response
        @test only(diagnostic_at(bgc, state, Temperature; auxiliary)) ≈ 0.75

        args = (0, 0, 0, 0, model_inputs(bgc, state; auxiliary)...)
        @test bgc(Val(:P_1), args...) ≈ 0.8 * state.P_1 * light_response * 0.75
        @test_throws ArgumentError construct(
            definition; parameter_overrides=(; light_optimum=0.0)
        )
        @test_throws ArgumentError construct(
            definition; parameter_overrides=(; cold_limit=31.0)
        )

        active = Agate.Runtime.active_parameters(bgc; light_optimum=(:P_1,))
        tendency(p) = Agate.Runtime.parameterized(bgc, p; active_parameters=active)(
            Val(:P_1), args...
        )
        reference = -0.8 * state.P_1 * 0.75 * light_response / 200
        @test ForwardDiff.derivative(p -> tendency([p]), 100.0) ≈ reference
        gradient = zeros(1)
        Enzyme.autodiff(
            Enzyme.set_runtime_activity(Enzyme.Reverse),
            Enzyme.Const(tendency),
            Enzyme.Active,
            Enzyme.Duplicated([100.0], gradient),
        )
        @test isapprox(only(gradient), reference; rtol=1e-5)
    end

    test_construction_error(
        ModelDefinition(;
            components=shared_components,
            processes=(
                growth=Growth(;
                    plankton=:P,
                    reference_resource=:N,
                    factors=(
                        environment=MultiDriverTestFactor(
                            ExternalTestFormulation(); state_plankton=:Z
                        ),
                    ),
                ),
            ),
            parameter_definitions=(
                maximum_rate=Parameter(1.0), environment_scale=Parameter(0.5)
            ),
        ),
        ":Z.nitrogen",
        "current logical plankton :P",
    )

    composite = ExternalCompositeFactor(
        ExternalCompositeFormulation(),
        (
            nutrient=NutrientResponse(
                Monod(); resource=:N, bindings=(half_saturation=:half,)
            ),
        ),
        (minimum_scale=:minimum_scale, maximum_scale=:maximum_scale),
    )
    definition = ModelDefinition(;
        components=multi_driver_definition.components,
        processes=(
            growth=Growth(;
                plankton=:P,
                reference_resource=:N,
                factors=(; environment=composite),
                bindings=(; maximum_rate=:growth_capacity),
            ),
        ),
        parameter_definitions=(
            growth_capacity=Parameter(2.0),
            half=Parameter(1.0),
            minimum_scale=Parameter(0.2),
            maximum_scale=Parameter(0.8),
        ),
    )
    bgc = construct(definition)
    state, auxiliary = (N=4.0, P_1=3.0), (PAR=2.0,)
    factors = diagnostic_at(bgc, state, AbstractFactor; auxiliary)
    @test keys(factors) == (
        :AbstractFactor_growth_P_1_environment,
        :AbstractFactor_growth_P_1_environment_nutrient,
    )
    @test all(isapprox.(values(factors), (0.4, 0.8)))
    @test only(diagnostic_at(bgc, state, NutrientResponse; auxiliary)) ≈ 0.8
    test_tendencies(bgc, state, (N=-2.4, P_1=2.4); auxiliary)
    modified = construct(definition; parameter_overrides=(; growth_capacity=4.0))
    @test only(values(diagnostic_at(modified, state, ExternalCompositeFactor; auxiliary))) ≈
        0.32

    active_rate = Agate.Runtime.active_parameters(bgc; growth_capacity=(:P_1,))
    composite_response(rate) = only(
        values(
            diagnostic_at(
                Agate.Runtime.parameterized(bgc, [rate]; active_parameters=active_rate),
                state,
                ExternalCompositeFactor;
                auxiliary,
            ),
        ),
    )
    @test ForwardDiff.derivative(composite_response, 2.0) ≈ -0.06
    @test_throws ArgumentError construct(
        definition; parameter_overrides=(minimum_scale=0.9,)
    )
    active = Agate.Runtime.active_parameters(bgc; minimum_scale=(:P_1,))
    @test_throws ArgumentError Agate.Runtime.parameterized(
        bgc, [0.9]; active_parameters=active
    )

    # PAR and the nested nutrient response scale only the oxygen gain.
    function routed_growth(factor)
        oxygen = FluxCoupling(
            gains=(O2=:oxygen_per_nitrogen,), factors=(environment=factor,)
        )
        growth = Growth(;
            plankton=:P,
            reference_resource=:N,
            couplings=(N=oxygen,),
            bindings=(maximum_rate=:growth_capacity,),
        )
        return ModelDefinition(;
            components=(; definition.components..., O2=Pool(:oxygen)),
            processes=(; growth),
            parameter_definitions=(;
                definition.parameter_definitions..., oxygen_per_nitrogen=Parameter(1.5)
            ),
        )
    end
    coupled = routed_growth(composite)
    model = construct(coupled)
    @test auxiliary_field_names(model) == [:PAR]
    test_tendencies(model, (; state..., O2=0.0), (N=-6.0, P_1=6.0, O2=3.6); auxiliary)
    @test_throws ArgumentError construct(coupled; parameter_overrides=(minimum_scale=0.9,))

    missing_pool = Threshold(>; any_of=(missing=:critical,))
    test_construction_error(routed_growth(missing_pool), "unknown component", ":missing")
    test_construction_error(
        routed_growth(MissingProcessRequirementFactor()),
        "unqualified process parameter requirement :unavailable_rate",
    )

    invalid_requirement = np_growth_definition(
        1.0; factors=(bad=MissingProcessRequirementFactor(),)
    )
    test_construction_error(
        invalid_requirement, "unqualified process parameter requirement :unavailable_rate"
    )

    invalid_growth = np_growth_definition(
        1.0;
        factors=(nutrients=NutrientResponse(Monod(); resource=:missing),),
        factor_parameters=(half_saturation=Parameter(0.1),),
    )
    test_construction_error(invalid_growth, "unknown components", ":missing")

    @test_throws MethodError Light(:smith; driver=:PAR)
    @test_throws MethodError Consumption(Quadratic(); consumers=:Z, resources=:P)
    @test_throws MethodError Agate.Processes.Remineralization(
        Quadratic(); sources=:D, destination=:N
    )
    @test_throws ArgumentError Growth(;
        plankton=(), reference_resource=:N, factors=(light=Light(Smith(); driver=:PAR),)
    )
    @test_throws ArgumentError Consumption(
        PreferentialGrazing(); consumers=(), resources=:P
    )
    @test_throws ArgumentError Consumption(
        PreferentialGrazing(); consumers=:Z, resources=(:P, 1)
    )

    for build_process in (
        () -> Growth(;
            plankton=(:P, :P),
            reference_resource=:N,
            factors=(light=Light(Smith(); driver=:PAR),),
        ),
        () -> Consumption(PreferentialGrazing(); consumers=(:Z, :Z), resources=:P),
        () -> Mortality(Linear(); plankton=(:P, :P)),
        () -> Agate.Processes.Remineralization(Linear(); sources=(:D, :D), destination=:N),
    )
        @test_throws ArgumentError build_process()
    end

    # Positional fields used to bypass validation and double growth.
    @test_throws MethodError Growth(
        FactorizedGrowth(), (:P, :P), (;), :N, (;), nothing, nothing, (;)
    )
end

@testset "Built-in parameter domains" begin
    nodes = (
        FactorizedGrowth(),
        Smith(),
        Geider(),
        ExponentialSaturation(),
        LinearInhibition(),
        LinearSaturation(),
        Monod(),
        Wroblewski1977(),
        Parker1993(),
        NormalizedDroop(),
        QuotaRegulatedMonod(),
        FrankTNorm(),
        Q10(:plankton),
        PreferentialGrazing(),
        HeterotrophicConsumption(),
        Loss(Linear(); source=:D),
        ParticleScavenging(),
        Mortality(Linear(); plankton=:P),
        Mortality(Quadratic(); plankton=:P, bindings=(minimum_biomass=:floor,)),
        Consumption(Linear(); consumers=:Z, resources=:P),
        Agate.Processes.Remineralization(Linear(); sources=:D, destination=:N),
        Products((a=:A, b=:B); fractions=(a=:fraction_a,)),
    )
    expected(node, name) =
        if node isa ExponentialSaturation && name === :light_scale
            :positive
        elseif node isa LinearSaturation && name === :light_threshold
            :positive
        elseif node isa Parker1993
            :positive
        elseif node isa HeterotrophicConsumption && name === :half_saturation
            :positive
        elseif name in (:exponent, :minimum_quota, :maximum_quota, :hill, :sharpness, :q10)
            :positive
        elseif name === :reference_temperature
            :finite
        elseif name in (:assimilation, :fraction)
            :unit_interval
        else
            :nonnegative
        end
    @test all(
        requirement.domain === expected(node, requirement.name) for node in nodes for
        requirement in parameter_requirements(node)
    )
    @test Tuple(
        (requirement.name, requirement.axes) for
        requirement in parameter_requirements(Parker1993())
    ) == ((:half_saturation, (:plankton,)), (:inhibitor_half_saturation, (:plankton,)))
    @test_throws ArgumentError Products((a=:A, b=:B); fractions=(a=:fa, b=:fb))
    @test_throws ArgumentError Agate.Processes.ParameterRequirement(
        :x, (:consumer, :consumer)
    )
end

@testset "Mortality above a biomass threshold" begin
    P = Plankton(;
        states=(carbon=:carbon, chlorophyll=nothing),
        reference_state=:carbon,
        size_structure=[1.0],
    )
    for (law, loss) in ((Linear(), 0.2), (Quadratic(), 0.4))
        mortality = Mortality(
            law; plankton=:P, products=:DOC, bindings=(minimum_biomass=:floor,)
        )
        @test map(r -> r.name, parameter_requirements(mortality)) ==
            (:rate, :minimum_biomass)
        definition = ModelDefinition(;
            components=(; P, DOC=Pool(:carbon)),
            processes=(; mortality),
            parameter_definitions=(rate=Parameter(0.1), floor=Parameter(1.0)),
        )
        model = construct(definition)
        state = (P_1_carbon=3.0, P_1_chlorophyll=0.3, DOC=0.0)
        expected = (P_1_carbon=-loss, P_1_chlorophyll=-0.1loss, DOC=loss)
        test_tendencies(model, state, expected)
        query = (; tracer=:P_1_chlorophyll, specific=true)
        @test only(diagnostic_at(model, state, :mortality; query...)) ≈ -loss / 3
        zero_floor = construct(definition; parameter_overrides=(floor=0.0,))
        absent = (; state..., P_1_carbon=0.0)
        @test iszero(only(diagnostic_at(zero_floor, absent, :mortality; query...)))
        for biomass in (0.0, 0.5, 1.0)
            low = (; state..., P_1_carbon=biomass)
            @test all(iszero, model_tendencies(model, low))
        end
    end
end

@testset "Coupled product fluxes" begin
    function definition(; store=:bound, companion=:C)
        ratios = NamedTuple{(companion,)}((:carbon_ratio,))
        target = CoupledProduct(:P; divert_to=store, fraction=:stored, losses=ratios)
        mortality = Mortality(Linear(); plankton=:X, products=target)
        release = Agate.Processes.Remineralization(
            Linear();
            sources=:bound,
            destination=CoupledProduct(:P; gains=ratios),
            factors=(light=Light(LinearSaturation(); driver=:PAR),),
            bindings=(rate=:release_rate,),
        )
        X = Plankton(;
            states=(biomass=:phosphorus,), reference_state=:biomass, size_structure=[1.0]
        )
        return ModelDefinition(;
            components=(; X, P=Pool(:phosphorus), bound=Pool(:phosphorus), C=Pool(:carbon)),
            processes=(; mortality, release),
            parameter_definitions=(
                rate=Parameter(0.5),
                stored=Parameter(0.25),
                carbon_ratio=Parameter(4.0),
                release_rate=Parameter(0.25),
                light_threshold=Parameter(10.0),
            ),
        )
    end
    model = construct(definition())
    state = (X_1=8.0, P=0.0, bound=2.0, C=5.0)
    expected = (X_1=-4.0, P=3.25, bound=0.75, C=-3.0)
    test_tendencies(model, state, expected; auxiliary=(PAR=5.0,))
    test_construction_error(
        definition(; store=:C, companion=:other), "expected :phosphorus"
    )
    test_construction_error(definition(; companion=:missing), "unknown coupled pool")
    test_construction_error(
        definition(), "unit_interval"; parameter_overrides=(stored=1.1,)
    )
    test_construction_error(
        definition(), "nonnegative"; parameter_overrides=(carbon_ratio=-1.0,)
    )
    @test_throws ArgumentError CoupledProduct(:P; divert_to=:bound)
    @test_throws ArgumentError CoupledProduct(:P; losses=(C=:ratio,), gains=(C=:ratio,))
end

@testset "Conditional remineralization and product routing" begin
    acceptors = (O2=:oxygen_critical, NO3=:nitrate_critical)
    @test_throws ArgumentError Threshold(==; any_of=acceptors)
    @test_throws ArgumentError Threshold(>; any_of=(;))
    oxygen(op) = (oxygen=Threshold(op; any_of=(O2=:oxygen_critical,)),)
    for op in (>, >=, <, <=)
        law = formulation(oxygen(op).oxygen)
        @test Agate.Processes.factor_value(law, 6.0f0, 6.0f0) === Float32(op(6, 6))
    end
    function turnover(source, destination, thresholds)
        return Agate.Processes.Remineralization(
            Linear();
            sources=source,
            destination,
            factors=(acceptor=Threshold(>=; any_of=thresholds),),
            bindings=(rate=:turnover_rate,),
        )
    end
    phosphate = CoupledProduct(
        :PO4;
        couplings=(
            oxic=FluxCoupling(; losses=(O2=:oxygen_ratio,), factors=oxygen(>)),
            anoxic=FluxCoupling(;
                losses=(NO3=:nitrate_ratio,), gains=(ALK=:nitrate_ratio,), factors=oxygen(<)
            ),
        ),
    )
    ammonium = CoupledProduct(:NH4; factors=oxygen(>=))
    components = (
        DOP=Pool(:phosphorus),
        PO4=Pool(:phosphorus),
        DON=Pool(:nitrogen),
        NH4=Pool(:nitrogen),
        NO3=Pool(:nitrogen),
        O2=Pool(:oxygen),
        ALK=Pool(:alkalinity),
    )
    processes = (
        phosphorus=turnover(:DOP, phosphate, acceptors),
        nitrogen=turnover(:DON, ammonium, reverse(acceptors)),
    )
    parameters = (
        turnover_rate=Parameter(0.5),
        oxygen_critical=Parameter(6.0),
        nitrate_critical=Parameter(0.01),
        oxygen_ratio=Parameter(4.0),
        nitrate_ratio=Parameter(2.0),
    )
    definition = ModelDefinition(; components, processes, parameter_definitions=parameters)
    model = construct(definition)
    state = (DOP=2.0, PO4=0.0, DON=6.0, NH4=3.0, NO3=0.0, O2=6.0, ALK=0.0)
    # At the oxygen threshold turnover continues without either acceptor debit.
    expected = (DOP=-1.0, PO4=1.0, DON=-3.0, NH4=3.0, NO3=0.0, O2=0.0, ALK=0.0)
    test_tendencies(model, state, expected)
    oxic = test_tendencies(model, (; state..., O2=7.0), (; expected..., O2=-4.0))
    @test model_tendencies(model, (; state..., O2=7.0, NO3=1.0)) == oxic
    low = (; state..., O2=5.0, NO3=0.01)
    test_tendencies(model, low, (; expected..., NH4=0.0, NO3=-2.0, ALK=2.0))
    @test only(diagnostic_at(model, low, :phosphorus; tracer=:NO3)) ≈ -2.0
    depleted = (; low..., NO3=0.009)
    @test all(iszero, model_tendencies(model, depleted))
    active = Agate.Runtime.active_parameters(model; oxygen_critical=true)
    shifted = Agate.Runtime.parameterized(model, [4.0]; active_parameters=active)
    @test model_tendencies(shifted, depleted) == oxic
end

@testset "Authored process validation" begin
    single = nitrogen_plankton([1.0])
    light = Light(Smith(); driver=:PAR)
    function carbon_growth(; element=:nitrogen, composition=(nitrogen=:nitrogen_to_carbon,))
        plankton = Plankton(;
            states=(carbon=:carbon,),
            reference_state=:carbon,
            size_structure=[1.0],
            composition,
        )
        growth = Growth(;
            plankton=:P,
            reference_resource=:DIC,
            additional_resources=(nitrogen=:DIN,),
            factors=(
                light=Light(Geider(); driver=:PAR),
                nutrients=NutrientLimitation(
                    Liebig(); responses=(nitrogen=NutrientResponse(Monod(); resource=:DIN),)
                ),
            ),
        )
        return ModelDefinition(;
            components=(P=plankton, DIC=Pool(:carbon), DIN=Pool(element)),
            processes=(; growth),
            parameter_definitions=(
                maximum_rate=Parameter(1.0),
                alpha=Parameter(0.01),
                chlorophyll_to_carbon_ratio=Parameter(0.03),
                half_saturation=Parameter(0.2),
                nitrogen_to_carbon=Parameter(0.15),
            ),
        )
    end
    @test_nowarn construct(carbon_growth())
    test_construction_error(
        carbon_growth(; element=:phosphorus),
        ":DIN",
        "element :phosphorus",
        "expected :nitrogen",
    )
    test_construction_error(
        carbon_growth(; composition=(;)),
        "process :growth",
        "additional_resources",
        "implicit composition",
    )

    consume = Consumption(
        PreferentialGrazing(); consumers=:Z, resources=:P, factors=(; light)
    )
    test_construction_error(
        ModelDefinition(;
            components=(Z=single, P=single),
            processes=(; consume),
            parameter_definitions=(
                maximum_rate=Parameter(1.0),
                half_saturation=Parameter(0.1),
                palatability=Parameter(1.0),
                assimilation=Parameter(0.7),
                alpha=Parameter(0.01),
            ),
        ),
        "process :consume",
        "Light",
        "Consumption",
        "not applicable",
    )
    mortality = Mortality(Linear(); plankton=:D)
    test_construction_error(
        ModelDefinition(;
            components=(D=Pool(:nitrogen),),
            processes=(; mortality),
            parameter_definitions=(rate=Parameter(0.1),),
        ),
        "process :mortality",
        "must be a Plankton",
    )
    remineralization = Agate.Processes.Remineralization(
        Linear(); sources=:D, destination=:N
    )
    test_construction_error(
        ModelDefinition(;
            components=(D=Pool(:nitrogen), N=Pool(:phosphorus)),
            processes=(; remineralization),
            parameter_definitions=(rate=Parameter(0.1),),
        ),
        "process :remineralization",
        "remineralization source :D",
        "element",
    )
end

@testset "Loss from a pool" begin
    decay = Loss(Linear(); source=:D, factors=(temperature=Temperature(Q10()),))
    definition = ModelDefinition(;
        components=(D=Pool(:carbon),),
        processes=(; decay),
        parameter_definitions=(
            rate=Parameter(0.1), q10=Parameter(2.0), reference_temperature=Parameter(10.0)
        ),
    )
    test_tendencies(
        construct(definition), (D=3.0,), (D=-0.6,); auxiliary=(temperature=20.0,)
    )

    scavenging = Loss(ParticleScavenging(); source=:metal, particles=:detritus)
    definition = ModelDefinition(;
        components=(metal=Pool(:iron), detritus=Pool(:carbon)),
        processes=(; scavenging),
        parameter_definitions=(
            rate=Parameter(0.5),
            exponent=Parameter(0.5),
            ligand_concentration=Parameter(2.0),
            stability_constant=Parameter(1.0),
        ),
    )
    model = construct(definition)
    # At total metal 2, one unit is bound. At 4.5, three units are free.
    for (metal, flux, specific) in ((0.0, 0.0, 1 / 3), (2.0, 1.0, 0.5), (4.5, 3.0, 2 / 3))
        state = (; metal, detritus=4.0)
        test_tendencies(model, state, (metal=-flux, detritus=0.0))
        @test only(diagnostic_at(model, state, Loss; tracer=:metal, specific=true)) ≈
            -specific
    end
    @test_throws ArgumentError construct(definition; parameter_overrides=(exponent=0.0,))
    @test_throws ArgumentError Loss(ParticleScavenging(); source=:D, particles=:D)

    # The optional limit applies to the flux and leaves the stored metal unchanged.
    limited = Loss(
        ParticleScavenging();
        source=:metal,
        particles=:detritus,
        bindings=(maximum_free_concentration=:limit,),
    )
    limited_definition = ModelDefinition(;
        components=definition.components,
        processes=(scavenging=limited,),
        parameter_definitions=(; definition.parameter_definitions..., limit=Parameter(0.5)),
    )
    model = construct(limited_definition)
    state = (metal=2.0, detritus=1.0)
    query = (tracer=:metal, specific=true)
    @test only(diagnostic_at(model, state, Loss; query...)) == -0.125
    active = Agate.Runtime.active_parameters(model; limit=true)
    problem = Agate.Runtime.ode_problem(
        model, state, 1.0; p=active.values, active_parameters=active
    )
    @test initial_rhs(problem) == [-0.25, 0.0]
    @test all(iszero, initial_rhs(problem, [0.0]))
    @test initial_rhs(problem) == [-0.25, 0.0]
    @test problem.u0 == [2.0, 1.0]
    disabled = construct(limited_definition; parameter_overrides=(limit=0.0,))
    @test iszero(only(diagnostic_at(disabled, (metal=0.0, detritus=1.0), Loss; query...)))
end

@testset "Parameter binding behavior and validation" begin
    components = (
        P=nitrogen_plankton([1.0]),
        Z=nitrogen_plankton([10.0]),
        D=Pool(:nitrogen),
        E=Pool(:nitrogen),
        R=Pool(:nitrogen),
    )

    function remineralization(
        rate; factors=(;), parameters=(D_rate=Parameter(0.1), E_rate=Parameter(0.2))
    )
        process = Agate.Processes.Remineralization(
            Linear(); sources=(:D, :E), destination=:R, factors, bindings=(; rate)
        )
        return ModelDefinition(;
            components=(D=components.D, E=components.E, R=components.R),
            processes=(remineralization=process,),
            parameter_definitions=parameters,
        )
    end
    qualified = (D=:D_rate, E=:E_rate)
    qualified_model = construct(remineralization(qualified))
    test_tendencies(qualified_model, (D=2.0, E=3.0, R=0.0), (D=-0.2, E=-0.6, R=0.8))

    @testset "Temperature-dependent pool transfers" begin
        temperature = Temperature(
            Q10(:source); bindings=(q10=:q10, reference_temperature=:reference_temperature)
        )
        parameters = (
            D_rate=Parameter(0.1),
            E_rate=Parameter(0.2),
            q10=Parameter([2.0, 3.0]),
            reference_temperature=Parameter(10.0),
        )
        model = construct(remineralization(qualified; factors=(; temperature), parameters))
        auxiliary = (temperature=20.0,)
        test_tendencies(model, (D=2.0, E=3.0, R=0.0), (D=-0.4, E=-1.8, R=2.2); auxiliary)
        specific = diagnostic_at(
            model,
            (D=0.0, E=3.0, R=0.0),
            :remineralization;
            tracer=:D,
            specific=true,
            auxiliary,
        )
        @test only(specific) ≈ -0.2
    end

    @testset "Light-inhibited pool transfers" begin
        light = Light(LinearInhibition(); driver=:PAR, bindings=(light_threshold=:cutoff,))
        parameters = (D_rate=Parameter(0.1), E_rate=Parameter(0.2), cutoff=Parameter(10.0))
        model = construct(remineralization(qualified; factors=(; light), parameters))
        auxiliary = (PAR=2.5,)
        test_tendencies(model, (D=2.0, E=3.0, R=0.0), (D=-0.15, E=-0.45, R=0.6); auxiliary)
    end

    test_construction_error(remineralization((D=:D_rate,)), "no entry for qualifier :E")
    test_construction_error(
        remineralization((; qualified..., extra=:D_rate)), "unused qualifier", ":extra"
    )
    for (parameters, fragment) in (
        (nothing, "requires ModelDefinition.parameter_definitions"),
        ((), "must be a NamedTuple"),
        ((invalid=1,), "must contain only Parameter"),
        ((D_rate=Parameter(0.1),), "undeclared parameter :E_rate"),
    )
        test_construction_error(remineralization(qualified; parameters), fragment)
    end

    shared = Mortality(Linear(); plankton=(:P, :Z), bindings=(rate=:shared_mortality,))
    @test_throws MethodError Parameter(ConstantDefault(0.1); axes=:plankton)
    @test_throws ArgumentError ConstructionParameter(
        ConstantDefault(0.1); axes=(:consumer,)
    )

    test_construction_error(
        ModelDefinition(;
            components=(P=components.P, Z=components.Z),
            processes=(mortality=shared,),
            parameter_definitions=(
                shared_mortality=ConstructionParameter(
                    ConstantDefault(0.1); axes=:plankton
                ),
            ),
        ),
        "construction-only and cannot bind to a process requirement",
    )

    test_construction_error(
        ModelDefinition(;
            components=(P=components.P, Z=components.Z, D=components.D),
            processes=(
                mortality=shared,
                grazing=Consumption(
                    PreferentialGrazing();
                    consumers=:Z,
                    resources=:P,
                    bindings=(maximum_rate=:shared_mortality,),
                    unassimilated_products=:D,
                ),
            ),
            parameter_definitions=(
                shared_mortality=Parameter(0.1),
                half_saturation=Parameter(0.1),
                palatability=Parameter(1.0),
                assimilation=Parameter(0.7),
            ),
        ),
        "incompatible semantic axes",
    )

    test_construction_error(
        ModelDefinition(;
            components=(P=components.P, Z=components.Z),
            processes=(
                grazing=Consumption(
                    PreferentialGrazing();
                    consumers=:Z,
                    resources=:P,
                    bindings=(
                        palatability=:shared_interaction, assimilation=:shared_interaction
                    ),
                ),
            ),
            parameter_definitions=(
                maximum_rate=Parameter(0.1),
                half_saturation=Parameter(0.1),
                shared_interaction=Parameter(0.7),
            ),
        ),
        "incompatible scientific domains",
    )

    accidental = ModelDefinition(;
        components=(P=components.P, Z=components.Z),
        processes=(mortality=Mortality(Linear(); plankton=(:P, :Z)),),
        parameter_definitions=(rate=Parameter(ConstantDefault(0.1)),),
    )
    test_construction_error(accidental, "implicitly bound", ":rate")

    unknown = ModelDefinition(;
        components=(P=components.P,),
        processes=(mortality=Mortality(Linear(); plankton=:P, bindings=(missing=:rate,)),),
        parameter_definitions=(rate=Parameter(0.1),),
    )
    test_construction_error(unknown, "unknown requirements", ":missing")

    unknown_zero_requirement = np_growth_definition(
        1.0;
        factors=(
            nutrients=NutrientLimitation(
                Liebig();
                responses=(nitrogen=NutrientResponse(Monod(); resource=:N),),
                bindings=(missing=:half_saturation,),
            ),
        ),
        factor_parameters=(half_saturation=Parameter(0.1),),
    )
    test_construction_error(unknown_zero_requirement, "unknown requirements", ":missing")

    single_mortality = Mortality(Linear(); plankton=:P, bindings=(rate=:x,))
    lifecycle_cases = (
        (
            (x=Parameter(0.1), unused=Parameter(1.0)),
            "use ConstructionParameter for construction-only",
        ),
        (
            (x=Parameter(0.1), helper=ConstructionParameter(1.0)),
            "must be used by at least one DerivedDefault",
        ),
    )
    for (parameter_definitions, fragment) in lifecycle_cases
        test_construction_error(
            ModelDefinition(;
                components=(P=components.P,),
                processes=(mortality=single_mortality,),
                parameter_definitions,
            ),
            fragment,
        )
    end
end
