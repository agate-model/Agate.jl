using Test
using ForwardDiff
using Enzyme
using Agate.Components: Plankton, Pool, PlanktonStateRef
using Agate.Parameters: ConstantDefault, DerivedDefault, ConstructionParameter, Parameter
using Agate.Processes:
    AbstractFactor,
    AbstractFormulation,
    FactorizedGrowth,
    Smith,
    Geider,
    ExponentialSaturation,
    Monod,
    InhibitedMonod,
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
    NutrientResponse,
    QuotaResponse,
    NutrientUptake,
    Consumption,
    Mortality,
    Products,
    ModelDefinition,
    driver_identities,
    formulation,
    HeterotrophicConsumption,
    LinearMortality,
    QuadraticMortality,
    LinearRemineralization,
    canonicalize_model,
    participants,
    PreferentialGrazing,
    parameter_requirements,
    FactorPlanktonState,
    FactorProcessRequirement

import Agate.Processes: factor_inputs, factor_subfactors

struct ExternalTestFormulation <: AbstractFormulation end

struct BindingDependencyDefault end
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

@testset "Process authoring and canonicalization" begin
    @test Agate.ModelDefinition === ModelDefinition

    light = Light(Smith(); driver=:PAR)
    response = NutrientResponse(Monod(); resource=:N)
    inhibited = NutrientResponse(InhibitedMonod(); resource=:N, inhibitor=:A)
    parker = NutrientResponse(Parker1993(); resource=:N, inhibitor=:A)
    growth = Growth(;
        plankton=:P, reference_resource=:N, factors=(light=light, nutrients=response)
    )
    @test formulation(light) isa Smith
    @test last(factor_inputs(light)).requirement_name === :maximum_rate
    @test last(factor_inputs(Light(Geider(); driver=:PAR))).requirement_name ===
        :maximum_rate
    @test formulation(response) isa Monod
    @test formulation(inhibited) isa InhibitedMonod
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

    shared_driver_model = canonicalize_model(
        ModelDefinition(;
            components=(
                P=Plankton(; states=(nitrogen=:nitrogen,), reference_state=:nitrogen),
                Z=Plankton(; states=(nitrogen=:nitrogen,), reference_state=:nitrogen),
                N=Pool(:nitrogen),
            ),
            processes=(
                growth_Z=Growth(;
                    plankton=:Z,
                    reference_resource=:N,
                    factors=(
                        light=Light(Smith(); driver=:PAR),
                        nutrients=NutrientResponse(Monod(); resource=:N),
                    ),
                ),
                growth_P=Growth(;
                    plankton=:P,
                    reference_resource=:N,
                    factors=(
                        light=Light(Smith(); driver=:PAR),
                        nutrients=NutrientResponse(Monod(); resource=:N),
                    ),
                ),
            ),
        ),
    )
    @test driver_identities(shared_driver_model) == (:PAR,)

    multi_driver_definition = ModelDefinition(;
        components=(
            P=Plankton(;
                states=(nitrogen=:nitrogen,),
                reference_state=:nitrogen,
                size_structure=[1.0],
            ),
            N=Pool(:nitrogen),
        ),
        processes=(
            growth=Growth(;
                plankton=:P,
                reference_resource=:N,
                factors=(environment=MultiDriverTestFactor(ExternalTestFormulation()),),
            ),
        ),
        parameter_definitions=(
            maximum_rate=Parameter(1.0), environment_scale=Parameter(0.5)
        ),
    )
    multi_driver_model = canonicalize_model(multi_driver_definition)
    @test driver_identities(multi_driver_model) == (:temperature, :wind)
    multi_driver_bgc = Agate.Construction.construct(multi_driver_definition)
    @test multi_driver_bgc(Val(:P_1), 0, 0, 0, 0, 2.0, 1.0, 2.0, 3.0) == 5.0

    @testset "Custom Light and Temperature formulations" begin
        light = Light(
            TestPhotoinhibition(); driver=:PAR, bindings=(; optimum=:light_optimum)
        )
        temperature = Temperature(
            TestPeakedTemperature(); bindings=(; minimum=:cold_limit, maximum=:warm_limit)
        )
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
        bgc = Agate.Construction.construct(definition)
        state, auxiliary = (; N=4.0, P_1=0.1), (; PAR=50.0, temperature=25.0)
        light_response = 0.5exp(0.5)
        @test only(diagnostic_at(bgc, state, Light; auxiliary)) ≈ light_response
        @test only(diagnostic_at(bgc, state, Temperature; auxiliary)) ≈ 0.75

        args = (0, 0, 0, 0, values(state)..., values(auxiliary)...)
        @test bgc(Val(:P_1), args...) ≈ 0.8 * state.P_1 * light_response * 0.75
        @test_throws ArgumentError Agate.Construction.construct(
            definition; parameter_overrides=(; light_optimum=0.0)
        )
        @test_throws ArgumentError Agate.Construction.construct(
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

    @test_throws ArgumentError Agate.Construction.construct(
        ModelDefinition(;
            components=shared_driver_model.components,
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
            parameter_definitions=multi_driver_definition.parameter_definitions,
        ),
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
    bgc = Agate.Construction.construct(definition)
    state, auxiliary = (N=4.0, P_1=3.0), (PAR=2.0,)
    factor = diagnostic_at(bgc, state, ExternalCompositeFactor; auxiliary)
    @test only(values(factor)) ≈ 0.4
    @test only(diagnostic_at(bgc, state, NutrientResponse; auxiliary)) ≈ 0.8
    modified = Agate.Construction.construct(
        definition; parameter_overrides=(; growth_capacity=4.0)
    )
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
    @test length(Agate.Diagnostics.biogeochemical_diagnostics(bgc, AbstractFactor)) == 2
    @test_throws ArgumentError Agate.Construction.construct(
        definition; parameter_overrides=(minimum_scale=0.9,)
    )
    active = Agate.Runtime.active_parameters(bgc; minimum_scale=(:P_1,))
    @test_throws ArgumentError Agate.Runtime.parameterized(
        bgc, [0.9]; active_parameters=active
    )

    invalid_requirement = ModelDefinition(;
        components=multi_driver_definition.components,
        processes=(
            growth=Growth(;
                plankton=:P,
                reference_resource=:N,
                factors=(; bad=MissingProcessRequirementFactor()),
            ),
        ),
    )
    @test occursin(
        "unqualified process parameter requirement :unavailable_rate",
        canonicalization_error_message(invalid_requirement),
    )

    invalid_growth = ModelDefinition(;
        components=(
            P=Plankton(; states=(nitrogen=:nitrogen,), reference_state=:nitrogen),
            N=Pool(:nitrogen),
        ),
        processes=(
            growth=Growth(;
                plankton=:P,
                reference_resource=:N,
                factors=(nutrients=NutrientResponse(Monod(); resource=:missing),),
            ),
        ),
    )
    @test_throws ArgumentError canonicalize_model(invalid_growth)

    @test_throws MethodError Light(:smith; driver=:PAR)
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
        () -> Mortality(Agate.Processes.LinearMortality(); plankton=(:P, :P)),
        () -> Agate.Processes.Remineralization(
            Agate.Processes.LinearRemineralization(); sources=(:D, :D), destination=:N
        ),
    )
        @test_throws ArgumentError build_process()
    end

    @test_nowarn canonicalize_model(
        ModelDefinition(;
            components=(
                P=Plankton(; states=(nitrogen=:nitrogen,), reference_state=:nitrogen),
                N=Pool(:nitrogen),
            ),
            processes=(
                growth=Growth(;
                    plankton=:P,
                    reference_resource=:N,
                    factors=(light=Light(Smith(); driver=:PAR),),
                ),
            ),
        ),
    )

    wrong_element = ModelDefinition(;
        components=(
            P=Plankton(;
                states=(carbon=:carbon,),
                reference_state=:carbon,
                composition=(nitrogen=:nitrogen_to_carbon,),
            ),
            DIC=Pool(:carbon),
            DIN=Pool(:phosphorus),
        ),
        processes=(
            growth=Growth(;
                plankton=:P,
                reference_resource=:DIC,
                additional_resources=(nitrogen=:DIN,),
                factors=(
                    light=Light(Geider(); driver=:PAR),
                    nutrients=NutrientLimitation(
                        Liebig();
                        responses=(nitrogen=NutrientResponse(Monod(); resource=:DIN),),
                    ),
                ),
            ),
        ),
    )
    @test_throws ArgumentError canonicalize_model(wrong_element)

    # The original factor-free positional constructor remains supported.
    products = Products(:D)
    bindings = (rate=:loss,)
    mortality = Mortality(LinearMortality(), (:P,), products, bindings)
    @test (mortality.plankton, mortality.factors, mortality.products, mortality.bindings) ==
        ((:P,), (;), products, bindings)

    # Invalid built-in formulation combinations are rejected by their concrete objects or factor contract.
    @test_throws ArgumentError canonicalize_model(
        ModelDefinition(;
            components=(
                P=Plankton(; states=(nitrogen=:nitrogen,), reference_state=:nitrogen),
                Z=Plankton(; states=(nitrogen=:nitrogen,), reference_state=:nitrogen),
            ),
            processes=(
                grazing=Consumption(
                    PreferentialGrazing();
                    consumers=:Z,
                    resources=:P,
                    factors=(light=Light(Smith(); driver=:PAR),),
                ),
            ),
        ),
    )
end

@testset "Built-in parameter domains" begin
    nodes = (
        FactorizedGrowth(),
        Smith(),
        Geider(),
        ExponentialSaturation(),
        Monod(),
        InhibitedMonod(),
        Parker1993(),
        NormalizedDroop(),
        QuotaRegulatedMonod(),
        FrankTNorm(),
        Q10(:plankton),
        PreferentialGrazing(),
        HeterotrophicConsumption(),
        LinearMortality(),
        QuadraticMortality(),
        LinearRemineralization(),
        Products((a=:A, b=:B); fractions=(a=:fraction_a,)),
    )
    expected(node, name) =
        if node isa ExponentialSaturation && name === :light_scale
            :positive
        elseif node isa Parker1993
            :positive
        elseif node isa HeterotrophicConsumption && name === :half_saturation
            :positive
        elseif name in (:minimum_quota, :maximum_quota, :hill, :sharpness, :q10)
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

@testset "Canonicalization owns authored structure" begin
    single = Plankton(; states=(nitrogen=:nitrogen,), reference_state=:nitrogen)
    light = Light(Smith(); driver=:PAR)
    one_process(id, process, components) =
        ModelDefinition(; components, processes=NamedTuple{(id,)}((process,)))

    @test_nowarn canonicalize_model(
        one_process(
            :growth,
            Growth(;
                plankton=:P,
                reference_resource=:DIC,
                additional_resources=(nitrogen=:N,),
                factors=(light=light,),
            ),
            (
                P=Plankton(;
                    states=(carbon=:carbon,),
                    reference_state=:carbon,
                    composition=(nitrogen=:nitrogen_to_carbon,),
                ),
                DIC=Pool(:carbon),
                N=Pool(:nitrogen),
            ),
        ),
    )

    cases = (
        (
            "Growth resources require component composition",
            one_process(
                :growth,
                Growth(;
                    plankton=:P,
                    reference_resource=:DIC,
                    additional_resources=(nitrogen=:N,),
                    factors=(light=light,),
                ),
                (
                    P=Plankton(; states=(carbon=:carbon,), reference_state=:carbon),
                    DIC=Pool(:carbon),
                    N=Pool(:nitrogen),
                ),
            ),
            ("process :growth", "additional_resources", "implicit composition"),
        ),
        (
            "Light factor process compatibility",
            one_process(
                :consume,
                Consumption(
                    PreferentialGrazing();
                    consumers=:Z,
                    resources=:P,
                    factors=(light=light,),
                ),
                (Z=single, P=single),
            ),
            ("process :consume", "Light", "Consumption", "not applicable"),
        ),
        (
            "Mortality participant type",
            one_process(
                :mortality,
                Mortality(Agate.Processes.LinearMortality(); plankton=:D),
                (D=Pool(:nitrogen),),
            ),
            ("process :mortality", "must be a Plankton"),
        ),
        (
            "Remineralization element",
            one_process(
                :remineralization,
                Agate.Processes.Remineralization(
                    Agate.Processes.LinearRemineralization(); sources=:D, destination=:N
                ),
                (D=Pool(:nitrogen), N=Pool(:phosphorus)),
            ),
            ("process :remineralization", "remineralization source :D", "element"),
        ),
    )

    for (label, definition, fragments) in cases
        @testset "$label" begin
            message = canonicalization_error_message(definition)
            @test all(fragment -> occursin(fragment, message), fragments)
        end
    end

    parameter_cases = (
        (
            "unknown dependency",
            (a=Parameter(DerivedDefault(BindingDependencyDefault(); deps=(:missing,))),),
            "depends on undeclared parameter :missing",
        ),
        (
            "derived dependency",
            (
                a=Parameter(DerivedDefault(BindingDependencyDefault(); deps=(:b,))),
                b=Parameter(DerivedDefault(BindingDependencyDefault(); deps=(:base,))),
                base=Parameter(ConstantDefault(1.0)),
            ),
            "depends on derived parameter :b",
        ),
    )
    for (label, parameter_definitions, fragment) in parameter_cases
        @testset "$label" begin
            message = canonicalization_error_message(
                ModelDefinition(;
                    components=NamedTuple(), processes=NamedTuple(), parameter_definitions
                ),
            )
            @test occursin(fragment, message)
        end
    end
end

@testset "Missing parameter definitions" begin
    components = (D=Pool(:nitrogen), N=Pool(:nitrogen))
    processes = (
        remineralization=Agate.Processes.Remineralization(
            Agate.Processes.LinearRemineralization();
            sources=:D,
            destination=:N,
            bindings=(rate=:remineralization_rate,),
        ),
    )
    for parameter_definitions in ((), (invalid=1,))
        @test_throws ArgumentError canonicalize_model(
            ModelDefinition(; components, processes, parameter_definitions)
        )
    end
end

@testset "Parameter binding behavior and validation" begin
    components = (
        P=Plankton(;
            states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[1.0]
        ),
        Z=Plankton(;
            states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[10.0]
        ),
        D=Pool(:nitrogen),
        E=Pool(:nitrogen),
        R=Pool(:nitrogen),
    )

    qualified = Agate.Processes.Remineralization(
        Agate.Processes.LinearRemineralization();
        sources=(:D, :E),
        destination=:R,
        bindings=(rate=(D=:D_rate, E=:E_rate),),
    )
    qualified_model = Agate.Construction.construct(
        ModelDefinition(;
            components=(D=components.D, E=components.E, R=components.R),
            processes=(remineralization=qualified,),
            parameter_definitions=(D_rate=Parameter(0.1), E_rate=Parameter(0.2)),
        ),
    )
    tracer_order = Agate.Introspection.tracer_names(qualified_model)
    state = (D=2.0, E=3.0, R=0.0)
    args = (
        0.0, 0.0, 0.0, 0.0, Tuple(getproperty(state, tracer) for tracer in tracer_order)...
    )
    @test qualified_model(Val(:D), args...) ≈ -0.2
    @test qualified_model(Val(:E), args...) ≈ -0.6
    @test qualified_model(Val(:R), args...) ≈ 0.8

    shared = Mortality(
        Agate.Processes.LinearMortality();
        plankton=(:P, :Z),
        bindings=(rate=:shared_mortality,),
    )
    @test_throws MethodError Parameter(ConstantDefault(0.1); axes=:plankton)
    @test_throws ArgumentError ConstructionParameter(
        ConstantDefault(0.1); axes=(:consumer,)
    )

    construction_bound_error = canonicalization_error_message(
        ModelDefinition(;
            components=(P=components.P, Z=components.Z),
            processes=(mortality=shared,),
            parameter_definitions=(
                shared_mortality=ConstructionParameter(
                    ConstantDefault(0.1); axes=:plankton
                ),
            ),
        ),
    )
    @test occursin(
        "construction-only and cannot bind to a process requirement",
        construction_bound_error,
    )

    incompatible_axes_error = canonicalization_error_message(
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
    )
    @test occursin("incompatible semantic axes", incompatible_axes_error)

    @test_throws ArgumentError canonicalize_model(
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
    )

    accidental = ModelDefinition(;
        components=(P=components.P, Z=components.Z),
        processes=(
            mortality=Mortality(Agate.Processes.LinearMortality(); plankton=(:P, :Z)),
        ),
        parameter_definitions=(rate=Parameter(ConstantDefault(0.1)),),
    )
    @test_throws ArgumentError canonicalize_model(accidental)

    missing_qualifier = ModelDefinition(;
        components=(D=components.D, E=components.E),
        processes=(
            remineralization=Agate.Processes.Remineralization(
                Agate.Processes.LinearRemineralization();
                sources=(:D, :E),
                destination=:D,
                bindings=(rate=(D=:remineralization_rate,),),
            ),
        ),
        parameter_definitions=(remineralization_rate=Parameter(ConstantDefault(0.2)),),
    )
    @test_throws ArgumentError canonicalize_model(missing_qualifier)
    @test_throws ArgumentError canonicalize_model(
        ModelDefinition(;
            components=(D=components.D, E=components.E, R=components.R),
            processes=(
                remineralization=Agate.Processes.Remineralization(
                    Agate.Processes.LinearRemineralization();
                    sources=(:D, :E),
                    destination=:R,
                    bindings=(rate=(D=:D_rate, E=:E_rate, extra=:D_rate),),
                ),
            ),
            parameter_definitions=(D_rate=Parameter(0.1), E_rate=Parameter(0.2)),
        ),
    )

    unknown = ModelDefinition(;
        components=(P=components.P,),
        processes=(
            mortality=Mortality(
                Agate.Processes.LinearMortality();
                plankton=:P,
                bindings=(missing=:shared_mortality,),
            ),
        ),
        parameter_definitions=(shared_mortality=Parameter(ConstantDefault(0.1)),),
    )
    @test_throws ArgumentError canonicalize_model(unknown)

    unknown_zero_requirement = ModelDefinition(;
        components=(P=components.P, D=components.D),
        processes=(
            growth=Growth(;
                plankton=:P,
                reference_resource=:D,
                factors=(
                    light=Light(Smith(); driver=:PAR),
                    nutrients=NutrientLimitation(
                        Liebig();
                        responses=(nitrogen=NutrientResponse(Monod(); resource=:D),),
                        bindings=(missing=:shared_mortality,),
                    ),
                ),
            ),
        ),
        parameter_definitions=(half_saturation=Parameter(ConstantDefault(0.1)),),
    )
    @test_throws ArgumentError canonicalize_model(unknown_zero_requirement)

    single_mortality = Mortality(
        Agate.Processes.LinearMortality(); plankton=:P, bindings=(rate=:x,)
    )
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
        message = canonicalization_error_message(
            ModelDefinition(;
                components=(P=components.P,),
                processes=(mortality=single_mortality,),
                parameter_definitions,
            ),
        )
        @test occursin(fragment, message)
    end
end
