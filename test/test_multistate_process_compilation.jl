using Agate.Diagnostics:
    NPP, GrowthRelease, Biosynthesis, GrazingLoss, GrazingGain, HeterotrophicProduction
using Test
using ForwardDiff

using Agate.Components: Plankton, Pool
using Agate.Parameters: Parameter
using Agate.Processes:
    CappedSum,
    Consumption,
    ExternalSource,
    FluxCoupling,
    Geider,
    Growth,
    GrowthRateLimit,
    HeterotrophicConsumption,
    IvlevGrazing,
    Liebig,
    Linear,
    Monod,
    Mortality,
    ModelDefinition,
    MultiSourceUptake,
    NutrientLimitation,
    NutrientResponse,
    Parker1993,
    Photoacclimation,
    PreferentialGrazing,
    Products,
    Q10,
    Quadratic,
    Temperature,
    Wroblewski1977

# Explicit singleton diameters for tests of size-independent process behaviour.
singleton_plankton(; kwargs...) = Plankton(; size_structure=[1.0], kwargs...)

# An external law with its own parameters uses the same growth and pigment routes.
struct SaturatingPhotoacclimation <: Agate.Processes.AbstractFormulation end
function Agate.Processes.parameter_requirements(
    ::Photoacclimation{SaturatingPhotoacclimation}
)
    return (
        Agate.Processes.ParameterRequirement(:light_scale; domain=:positive),
        Agate.Processes.ParameterRequirement(:turnover, (:plankton,); domain=:nonnegative),
    )
end
function Agate.Processes.photoacclimation_rates(
    ::SaturatingPhotoacclimation, carbon, pigment, par, light, capacity, scale, turnover
)
    specific_growth = capacity * light / (light + scale)
    chlorophyll_tendency = 0.1 * specific_growth * carbon - turnover * pigment
    return (; specific_growth, chlorophyll_tendency)
end

# An external law shares one saturation response between two phosphorus pools.
struct SharedPhosphorus <: MultiSourceUptake{2} end
function Agate.Processes.source_limitations(::SharedPhosphorus, a, b)
    denominator = 1 + a + b
    return (a / denominator, b / denominator)
end

@testset "Multi-state process semantics" begin
    @testset "growth factors are optional" begin
        definition = ModelDefinition(;
            components=(
                P=singleton_plankton(; states=(carbon=:carbon,), reference_state=:carbon),
                DIC=Pool(:carbon),
            ),
            processes=(
                growth=Growth(;
                    plankton=:P,
                    reference_resource=:DIC,
                    bindings=(maximum_rate=:maximum_growth_rate,),
                ),
            ),
            parameter_definitions=(maximum_growth_rate=Parameter(0.5),),
        )
        model = Agate.Construction.construct(definition)
        test_tendencies(model, (P_1=2.0, DIC=10.0), (P_1=1.0, DIC=-1.0))
    end

    @testset "Resource ceilings on gross and retained growth" begin
        function limited_growth(rate_basis; resource=:O2, overrides...)
            rate_limit = GrowthRateLimit(
                Linear(); resource, rate_basis, bindings=(uptake_coefficient=:k,)
            )
            growth = Growth(;
                plankton=:B,
                reference_resource=:DOC,
                factors=(temperature=Temperature(Q10()),),
                rate_limit,
                products=:DIC,
            )
            definition = ModelDefinition(;
                components=(
                    B=singleton_plankton(;
                        states=(carbon=:carbon,), reference_state=:carbon
                    ),
                    DOC=Pool(:carbon),
                    DIC=Pool(:carbon),
                    O2=Pool(:oxygen),
                ),
                processes=(; growth),
                parameter_definitions=(
                    maximum_rate=Parameter(2.0),
                    product_fraction=Parameter(0.75),
                    q10=Parameter(2.0),
                    reference_temperature=Parameter(20.0),
                    k=Parameter(2.0),
                    resource_yield=Parameter(0.5),
                ),
            )
            return Agate.Construction.construct(
                definition; parameter_overrides=(; overrides...)
            )
        end
        state = (B_1=2.0, DOC=10.0, DIC=0.0, O2=0.25)
        auxiliary = (temperature=30.0,)
        for (basis, uptake) in ((:gross, 0.5), (:retained, 2.0))
            model = limited_growth(basis)
            expected = (B_1=uptake / 4, DOC=-uptake, DIC=3uptake / 4, O2=0.0)
            test_tendencies(model, state, expected; auxiliary)
            @test only(diagnostic_at(model, state, Temperature; auxiliary)) == 2
            @test only(
                diagnostic_at(model, state, Biosynthesis; auxiliary, specific=true)
            ) ≈ uptake / 8
            @test all(iszero, model_tendencies(model, (; state..., O2=-1.0); auxiliary))
            @test model_tendencies(model, (; state..., O2=5.0); auxiliary).B_1 == 2
        end
        released = limited_growth(:gross; product_fraction=1.0)
        @test model_tendencies(released, state; auxiliary).DIC == 0.5
        zero_retention = limited_growth(:retained; product_fraction=1.0)
        active = Agate.Runtime.active_parameters(zero_retention; product_fraction=(:B_1,))
        # At full release even nested AD perturbations must leave all fluxes zero.
        fraction = ForwardDiff.Dual(1.0, 1.0)
        for value in (1.0, fraction, ForwardDiff.Dual(fraction, one(fraction)))
            model = Agate.Runtime.parameterized(
                zero_retention, [value]; active_parameters=active
            )
            @test all(iszero, model_tendencies(model, state; auxiliary))
        end
        @test_throws ArgumentError limited_growth(:gross; resource=:B)
        @test_throws ArgumentError GrowthRateLimit(
            Linear(); resource=:O2, rate_basis=:other
        )
        retained = GrowthRateLimit(Linear(); resource=:O2, rate_basis=:retained)
        @test_throws ArgumentError Growth(;
            plankton=:B, reference_resource=:DOC, rate_limit=retained
        )
    end

    @testset "Parker and Monod share a positive half-saturation" begin
        growth(resource, formulation; kwargs...) = Growth(;
            plankton=:P,
            reference_resource=resource,
            bindings=(maximum_rate=:mu,),
            factors=(nutrients=NutrientResponse(formulation; resource, kwargs...),),
        )
        definition = ModelDefinition(;
            components=(
                P=singleton_plankton(;
                    states=(nitrogen=:nitrogen,), reference_state=:nitrogen
                ),
                N=Pool(:nitrogen),
                A=Pool(:nitrogen),
            ),
            processes=(
                nitrate=growth(
                    :N,
                    Parker1993();
                    inhibitor=:A,
                    bindings=(half_saturation=:KN, inhibitor_half_saturation=:KA),
                ),
                ammonium=growth(:A, Monod(); bindings=(half_saturation=:KA,)),
            ),
            parameter_definitions=(mu=Parameter(1.0), KN=Parameter(2.0), KA=Parameter(1.0)),
        )
        model = Agate.Construction.construct(definition)
        active = Agate.Runtime.active_parameters(model; KA=(:P_1,))
        @test length(active) == 1
        updated = Agate.Runtime.parameterized(model, [3.0]; active_parameters=active)
        test_tendencies(updated, (P_1=2.0, N=2.0, A=1.0), (P_1=1.25, N=-0.75, A=-0.5))
        @test_throws ArgumentError Agate.Construction.construct(
            definition; parameter_overrides=(KA=0.0,)
        )
        @test_throws ArgumentError Agate.Runtime.parameterized(
            model, [0.0]; active_parameters=active
        )
    end

    @testset "One growth demand per element across alternative sources" begin
        nitrogen = (:NH4, :NO2, :NO3)
        phosphorus = (:PO4, :DOP)
        reduced = NutrientResponse(
            Monod(); resource=:NH4, bindings=(half_saturation=:ammonium_half_saturation,)
        )
        oxidised = NutrientResponse(
            Wroblewski1977();
            resources=(:NO2, :NO3),
            inhibitor=:NH4,
            bindings=(half_saturation=:oxidised_half_saturation,),
        )
        response = NutrientLimitation(CappedSum(); responses=(; reduced, oxidised))
        nutrients = NutrientLimitation(
            Liebig();
            responses=(
                phosphorus=NutrientResponse(SharedPhosphorus(); resources=phosphorus),
                nitrogen=response,
            ),
        )
        function definition(
            supply=nitrogen,
            phosphorus_supply=phosphorus;
            factors=(; nutrients),
            nitrite=Pool(:nitrogen),
            rate_limit=nothing,
            parameters=(;),
            couplings=(;),
        )
            growth = Growth(;
                plankton=:P,
                reference_resource=:DIC,
                additional_resources=(nitrogen=supply, phosphorus=phosphorus_supply),
                factors,
                rate_limit,
                couplings,
            )
            return ModelDefinition(;
                components=(
                    P=singleton_plankton(;
                        states=(carbon=:carbon,),
                        reference_state=:carbon,
                        composition=(nitrogen=:nc, phosphorus=:pc),
                    ),
                    DIC=Pool(:carbon),
                    NH4=Pool(:nitrogen),
                    NO2=nitrite,
                    NO3=Pool(:nitrogen),
                    PO4=Pool(:phosphorus),
                    DOP=Pool(:phosphorus),
                    ALK=Pool(:alkalinity),
                ),
                processes=(; growth),
                parameter_definitions=(
                    maximum_rate=Parameter(1.0),
                    nc=Parameter(0.25),
                    pc=Parameter(0.1),
                    ammonium_half_saturation=Parameter(1.0),
                    oxidised_half_saturation=Parameter(2.0),
                    inhibition=Parameter(log(4 / 3)),
                    parameters...,
                ),
            )
        end
        model = Agate.Construction.construct(definition())
        state = (P_1=2.0, DIC=10.0, NH4=1.0, NO2=2.0, NO3=6.0, PO4=1.0, DOP=3.0, ALK=0.0)
        # N contributions sum to 1.1. Only limitation is capped. P limits growth to 0.8.
        @test only(diagnostic_at(model, state, NutrientLimitation{CappedSum})) == 1
        @test only(diagnostic_at(model, state, NutrientLimitation{Liebig})) ≈ 0.8
        factors = diagnostic_at(model, state, Agate.Processes.AbstractFactor)
        @test all(value -> value isa Number, values(factors))
        test_tendencies(
            model,
            state,
            (
                P_1=1.6,
                DIC=-1.6,
                NH4=-0.4 * 10 / 22,
                NO2=-0.4 * 3 / 22,
                NO3=-0.4 * 9 / 22,
                PO4=-0.04,
                DOP=-0.12,
            ),
        )
        reordered = Agate.Construction.construct(definition(reverse(nitrogen)))
        test_tendencies(reordered, state, model_tendencies(model, state))
        starved = merge(state, (NH4=0.0, NO2=0.0, NO3=0.0))
        @test all(iszero, model_tendencies(model, starved))
        # Halving gross growth must halve every withdrawal without changing source shares.
        limited = Agate.Construction.construct(
            definition(;
                rate_limit=GrowthRateLimit(Linear(); resource=:DIC),
                parameters=(
                    uptake_coefficient=Parameter(0.08), resource_yield=Parameter(0.5)
                ),
            ),
        )
        test_tendencies(limited, state, map(x -> x / 2, model_tendencies(model, state)))
        @test all(iszero, model_tendencies(limited, starved))
        @test diagnostic_at(limited, state, Agate.Processes.AbstractFactor) == factors

        ammonium = merge(starved, (NH4=1.0,))
        test_tendencies(model, ammonium, (P_1=1.0, NH4=-0.25, NO2=0.0, NO3=0.0))
        nitrate = merge(starved, (NO3=2.0,))
        test_tendencies(model, nitrate, (P_1=1.0, NH4=0.0, NO2=0.0, NO3=-0.25))

        # External phosphorus leaves all three nitrogen shares in response order.
        external = Agate.Construction.construct(
            definition(reverse(nitrogen), ExternalSource(); factors=(nitrogen=response,))
        )
        test_tendencies(
            external,
            state,
            (
                P_1=2.0,
                DIC=-2.0,
                NH4=-0.5 * 10 / 22,
                NO2=-0.5 * 3 / 22,
                NO3=-0.5 * 9 / 22,
                PO4=0.0,
                DOP=0.0,
            ),
        )
        @test all(iszero, model_tendencies(external, starved))

        # The same mineral ratio drives two debits. Only nitrate uptake offsets one.
        mineral = FluxCoupling(losses=(DIC=:mineral, ALK=(:mineral, :charge)))
        nitrate_gain = FluxCoupling(gains=(ALK=:equivalents,))
        coupled = Agate.Construction.construct(
            definition(
                reverse(nitrogen);
                couplings=(DIC=mineral, NO3=nitrate_gain),
                parameters=(
                    mineral=Parameter(0.5),
                    charge=Parameter(2.0),
                    equivalents=Parameter(1.0),
                ),
            ),
        )
        for (no2, no3, share) in ((2.0, 6.0, 9 / 22), (6.0, 2.0, 3 / 22))
            inputs = (; state..., NO2=no2, NO3=no3)
            flux = model_tendencies(coupled, inputs)
            @test flux.P_1 ≈ 1.6
            @test flux.DIC ≈ -2.4
            @test flux.NO3 ≈ -0.4 * share
            @test flux.ALK ≈ -1.6 + 0.4 * share
            @test only(diagnostic_at(coupled, inputs, :growth; tracer=:ALK)) ≈ flux.ALK
        end
        active = Agate.Runtime.active_parameters(coupled; mineral=true)
        vary(x) = Agate.Runtime.parameterized(coupled, [x]; active_parameters=active)
        @test model_tendencies(vary(0.0), state).DIC ≈ -1.6
        @test ForwardDiff.derivative(x -> model_tendencies(vary(x), state).ALK, 0.5) ≈ -3.2
        @test_throws ArgumentError vary(-0.1)
        @test all(iszero, model_tendencies(coupled, starved))
        test_construction_error(definition(; couplings=(ALK=mineral,)), "coupling source")
        invalid = FluxCoupling(gains=(P=:ratio,))
        test_construction_error(definition(; couplings=(NO3=invalid,)), "must be a Pool")
        @test_throws ArgumentError FluxCoupling(gains=(ALK=:a,), losses=(ALK=:b,))
        @test_throws ArgumentError FluxCoupling(losses=(DIC=(),))

        @test_throws ArgumentError NutrientLimitation(
            CappedSum(); responses=(first=reduced, second=reduced)
        )
        @test_throws ArgumentError NutrientLimitation(CappedSum(); responses=(; response))
        @test_throws ArgumentError NutrientResponse(
            SharedPhosphorus(); resources=(:PO4, :PO4)
        )
        mislabeled = NutrientLimitation(
            Liebig(); responses=(iron=response, phosphorus=nutrients.responses.phosphorus)
        )
        test_construction_error(definition(; factors=(; mislabeled)), "expected :iron")
        test_construction_error(definition(; factors=(; nutrients, oxidised)), "CappedSum")
        @test_throws ArgumentError definition((:NH4, ExternalSource()))
        test_construction_error(definition(ExternalSource()), "additional_resources")
        test_construction_error(definition(:NO3), "additional_resources")
        test_construction_error(definition((:NH4, :NO3)), "additional_resources")
        test_construction_error(definition(; factors=(;)), "multi-source response")
        test_construction_error(
            definition(; factors=(; nutrients, response)), "multiple uptake"
        )
        test_construction_error(
            definition(; nitrite=Pool(:phosphorus)), ":NO2", ":nitrogen"
        )
    end

    @testset "growth permits non-elemental physiological states" begin
        definition = ModelDefinition(;
            components=(
                P=singleton_plankton(;
                    states=(carbon=:carbon, chlorophyll=nothing), reference_state=:carbon
                ),
                DIC=Pool(:carbon),
            ),
            processes=(
                growth=Growth(;
                    plankton=:P,
                    reference_resource=:DIC,
                    bindings=(maximum_rate=:maximum_growth_rate,),
                    factors=(
                        nutrients=NutrientResponse(
                            Monod();
                            resource=:DIC,
                            bindings=(half_saturation=:half_saturation,),
                        ),
                    ),
                ),
            ),
            parameter_definitions=(
                maximum_growth_rate=Parameter(0.5), half_saturation=Parameter(1.0)
            ),
        )
        model = Agate.Construction.construct(definition)
        test_tendencies(
            model,
            (P_1_carbon=2.0, P_1_chlorophyll=1.0, DIC=1.0),
            (P_1_carbon=0.5, P_1_chlorophyll=0.0, DIC=-0.5),
        )
    end

    @testset "Geider growth couples carbon and chlorophyll" begin
        growth = Growth(
            Photoacclimation(Geider(); driver=:PAR, effective_driver=:weighted_PAR);
            plankton=:P,
            reference_resource=:DIC,
            additional_resources=(nitrogen=:DIN,),
            factors=(
                nutrient=NutrientResponse(Monod(); resource=:DIN),
                temperature=Temperature(Q10()),
            ),
            bindings=(maximum_rate=:capacity,),
        )
        definition = ModelDefinition(;
            components=(
                P=singleton_plankton(;
                    states=(carbon=:carbon, chlorophyll=nothing),
                    reference_state=:carbon,
                    composition=(nitrogen=:nitrogen_to_carbon,),
                ),
                DIC=Pool(:carbon),
                DIN=Pool(:nitrogen),
            ),
            processes=(growth=growth,),
            parameter_definitions=(
                capacity=Parameter(4.0),
                alpha=Parameter(1.0),
                minimum_par=Parameter(0.1),
                minimum_chlorophyll_ratio=Parameter(0.1),
                maximum_chlorophyll_ratio=Parameter(0.5),
                acclimation_rate=Parameter(0.2),
                nitrogen_to_carbon=Parameter(0.25),
                half_saturation=Parameter(1.0),
                q10=Parameter(2.0),
                reference_temperature=Parameter(20.0),
            ),
        )
        model = Agate.Construction.construct(definition)
        state = (P_1_carbon=2.0, P_1_chlorophyll=0.25, DIC=10.0, DIN=1.0)
        auxiliary = (PAR=5.0, weighted_PAR=4.0, temperature=10.0)

        # Both factors halve capacity before light saturation. Current Chl:C is
        # 0.125 and its target is 0.25.
        specific = 1 - exp(-0.5)
        growth_rate = 2 * specific
        pigment = specific^2 + 0.05
        test_tendencies(
            model,
            state,
            (
                P_1_carbon=growth_rate,
                P_1_chlorophyll=pigment,
                DIC=-growth_rate,
                DIN=-0.25 * growth_rate,
            );
            auxiliary,
        )
        @test only(diagnostic_at(model, state, NPP; auxiliary, specific=true)) ≈ specific
        @test only(diagnostic_at(model, state, GrowthRelease; auxiliary)) == 0
        @test only(diagnostic_at(model, state, NutrientResponse; auxiliary)) ≈ 0.5
        @test only(
            diagnostic_at(model, state, :growth; auxiliary, tracer=:P_1_chlorophyll)
        ) ≈ pigment

        # The cutoff uses total PAR. Pigment can still relax in either direction.
        threshold = merge(auxiliary, (PAR=0.1,))
        dark = merge(auxiliary, (PAR=0.0, weighted_PAR=0.0))
        @test model_tendencies(model, state; auxiliary=threshold).P_1_carbon == 0
        @test model_tendencies(model, state; auxiliary=dark).P_1_chlorophyll ≈ 0.15
        starved = model_tendencies(model, merge(state, (DIN=0.0,)); auxiliary)
        @test starved.P_1_carbon == starved.DIC == starved.DIN == 0
        @test starved.P_1_chlorophyll ≈ -0.01
        @test_throws ArgumentError Agate.Construction.construct(
            definition; parameter_overrides=(minimum_chlorophyll_ratio=0.6,)
        )
        inactive = Agate.Construction.construct(definition; plankton_pfts=(P=0,))
        @test isempty(Agate.Introspection.auxiliary_field_names(inactive))
    end

    @testset "External photoacclimation law with product release" begin
        growth = Growth(
            Photoacclimation(
                SaturatingPhotoacclimation(); driver=:sun, chlorophyll_state=:pigment
            );
            plankton=:P,
            reference_resource=:DIC,
            products=:DOC,
            bindings=(turnover=:pigment_loss,),
        )
        model = Agate.Construction.construct(
            ModelDefinition(;
                components=(
                    P=singleton_plankton(;
                        states=(carbon=:carbon, pigment=nothing), reference_state=:carbon
                    ),
                    DIC=Pool(:carbon),
                    DOC=Pool(:carbon),
                ),
                processes=(growth=growth,),
                parameter_definitions=(
                    maximum_rate=Parameter(2.0),
                    light_scale=Parameter(3.0),
                    pigment_loss=Parameter(0.5),
                    product_fraction=Parameter(0.25),
                ),
            ),
        )
        state = (P_1_carbon=2.0, P_1_pigment=0.25, DIC=10.0, DOC=0.0)
        auxiliary = (sun=3.0,)
        test_tendencies(
            model, state, (P_1_carbon=1.5, P_1_pigment=0.075, DIC=-2.0, DOC=0.5); auxiliary
        )
        @test only(diagnostic_at(model, state, NPP; auxiliary)) == 2.0
        @test only(diagnostic_at(model, state, NPP; auxiliary, specific=true)) == 1.0
        @test only(diagnostic_at(model, state, GrowthRelease; auxiliary)) == 0.5
        dark = model_tendencies(model, state; auxiliary=(sun=0.0,))
        @test dark.P_1_carbon == dark.DIC == dark.DOC == 0
        @test dark.P_1_pigment == -0.125
    end

    @testset "component composition drives elemental growth" begin
        definition = ModelDefinition(;
            components=(
                P=Plankton(;
                    states=(carbon=:carbon,),
                    reference_state=:carbon,
                    size_structure=[1.0, 2.0],
                    composition=(nitrogen=:nitrogen_to_carbon,),
                ),
                DIC=Pool(:carbon),
                DIN=Pool(:nitrogen),
            ),
            processes=(
                growth=Growth(;
                    plankton=:P,
                    reference_resource=:DIC,
                    additional_resources=(nitrogen=:DIN,),
                    bindings=(maximum_rate=:maximum_growth_rate,),
                    factors=(
                        carbon=NutrientResponse(
                            Monod();
                            resource=:DIC,
                            bindings=(half_saturation=:half_saturation,),
                        ),
                    ),
                ),
            ),
            parameter_definitions=(
                maximum_growth_rate=Parameter(0.5),
                half_saturation=Parameter(0.0),
                nitrogen_to_carbon=Parameter([0.2, 0.4]),
            ),
        )
        model = Agate.Construction.construct(definition)
        test_tendencies(
            model,
            (P_1=2.0, P_2=3.0, DIC=10.0, DIN=10.0),
            (P_1=1.0, P_2=1.5, DIC=-2.5, DIN=-0.8),
        )
        @test_throws ArgumentError Agate.Construction.construct(
            definition; parameter_overrides=(nitrogen_to_carbon=[0.2, -0.1],)
        )
    end

    @testset "growth products close every implicit element" begin
        components = (
            P=singleton_plankton(;
                states=(carbon=:carbon,),
                reference_state=:carbon,
                composition=(nitrogen=:nitrogen_to_carbon,),
            ),
            DIC=Pool(:carbon),
            DIN=Pool(:nitrogen),
            DOC=Pool(:carbon),
            DON=Pool(:nitrogen),
            O2=Pool(:oxygen),
        )
        growth(products, additional_resources) = Growth(;
            plankton=:P,
            reference_resource=:DIC,
            additional_resources,
            products,
            couplings=(P=FluxCoupling(gains=(O2=:oxygen_per_biomass,)),),
            bindings=(
                maximum_rate=:maximum_growth_rate, product_fraction=:exudation_fraction
            ),
        )
        parameter_definitions = (
            maximum_growth_rate=Parameter(0.5),
            nitrogen_to_carbon=Parameter(0.2),
            exudation_fraction=Parameter(0.2),
            oxygen_per_biomass=Parameter(1.5),
        )

        products = Products((exudate=(carbon=:DOC, nitrogen=:DON),))
        definition(products, resources=(nitrogen=:DIN,)) = ModelDefinition(;
            components,
            processes=(growth=growth(products, resources),),
            parameter_definitions,
        )
        model = Agate.Construction.construct(definition(products))
        state = (P_1=2.0, DIC=10.0, DIN=10.0, DOC=0.0, DON=0.0, O2=0.0)
        expected = (P_1=0.8, DIC=-1.0, DIN=-0.2, DOC=0.2, DON=0.04, O2=1.2)
        test_tendencies(model, state, expected)
        diagnostic = diagnostic_at(model, state, :growth)
        @test all(
            diagnostic[Symbol("growth_", name)] ≈ value for (name, value) in pairs(expected)
        )
        for (selector, value) in ((GrowthRelease, 0.2), (Biosynthesis, 0.8))
            @test only(diagnostic_at(model, state, selector; tracer=:P_1)) ≈ value
        end
        @test only(
            diagnostic_at(
                model, merge(state, (P_1=0.0,)), Growth; tracer=:P_1, specific=true
            ),
        ) ≈ 0.4

        external = Agate.Construction.construct(
            definition(products, (nitrogen=ExternalSource(),))
        )
        for DIN in (0.0, state.DIN)
            test_tendencies(external, merge(state, (; DIN)), merge(expected, (DIN=0.0,)))
        end
        test_construction_error(definition(products, (;)), "implicit composition")

        for invalid in (Products(:DOC), Products((exudate=(carbon=:DOC,),)))
            @test_throws ArgumentError Agate.Construction.construct(definition(invalid))
        end
    end

    @testset "growth products require sourced elements" begin
        products = Products((exudate=(nitrogen=:DON, carbon=:DOC),))
        parameter_definitions = (
            maximum_growth_rate=Parameter(0.5), product_fraction=Parameter(0.25)
        )
        growth = Growth(;
            plankton=:P,
            reference_resource=:DIN,
            products,
            bindings=(
                maximum_rate=:maximum_growth_rate, product_fraction=:product_fraction
            ),
        )
        for states in ((nitrogen=:nitrogen,), (nitrogen=:nitrogen, carbon=:carbon))
            components = (
                P=singleton_plankton(; states, reference_state=:nitrogen),
                DIN=Pool(:nitrogen),
                DON=Pool(:nitrogen),
                DOC=Pool(:carbon),
            )
            test_construction_error(
                ModelDefinition(; components, processes=(; growth), parameter_definitions),
                "growth products product elements",
            )
        end

        components = (
            P=singleton_plankton(; states=(nitrogen=:nitrogen,), reference_state=:nitrogen),
            DIN=Pool(:nitrogen),
            DON=Pool(:nitrogen),
        )
        definition = ModelDefinition(;
            components,
            processes=(
                growth=Growth(;
                    plankton=:P,
                    reference_resource=:DIN,
                    products=Products((exudate=:DON,)),
                    bindings=(
                        maximum_rate=:maximum_growth_rate,
                        product_fraction=:product_fraction,
                    ),
                ),
            ),
            parameter_definitions,
        )
        model = Agate.Construction.construct(definition)
        test_tendencies(model, (P_1=2.0, DIN=10.0, DON=0.0), (P_1=0.75, DIN=-1.0, DON=0.25))
    end

    @testset "heterogeneous prey preserve shared grazing and elemental budgets" begin
        components = (
            P1=singleton_plankton(;
                states=(carbon=:carbon,),
                reference_state=:carbon,
                composition=(nitrogen=:p1_n2c,),
            ),
            P2=singleton_plankton(;
                states=(carbon=:carbon,),
                reference_state=:carbon,
                composition=(nitrogen=:p2_n2c,),
            ),
            Z=singleton_plankton(;
                states=(carbon=:carbon, nitrogen=:nitrogen), reference_state=:carbon
            ),
            DOC=Pool(:carbon),
            DON=Pool(:nitrogen),
        )
        processes = (
            grazing=Consumption(
                PreferentialGrazing();
                consumers=:Z,
                resources=(:P1, :P2),
                unassimilated_products=Products((organic=(carbon=:DOC, nitrogen=:DON),)),
            ),
        )
        parameter_definitions = (
            maximum_rate=Parameter(1.0),
            half_saturation=Parameter(1.0),
            palatability=Parameter(1.0),
            assimilation=Parameter(0.5),
            p1_n2c=Parameter(0.2),
            p2_n2c=Parameter(0.4),
        )
        model = Agate.Construction.construct(
            ModelDefinition(; components, processes, parameter_definitions)
        )
        state = (P1_1=1.0, P2_1=1.0, Z_1_carbon=1.0, Z_1_nitrogen=0.1, DOC=0.0, DON=0.0)
        # Both prey lose 1/3 C. Their different N:C ratios give a combined loss of 0.2 N.
        expected = (
            P1_1=-1 / 3, P2_1=-1 / 3, Z_1_carbon=1 / 3, Z_1_nitrogen=0.1, DOC=1 / 3, DON=0.1
        )
        t = test_tendencies(model, state, expected)
        @test isapprox(t.P1_1 + t.P2_1 + t.Z_1_carbon + t.DOC, 0; atol=1e-12)
        @test isapprox(0.2 * t.P1_1 + 0.4 * t.P2_1 + t.Z_1_nitrogen + t.DON, 0; atol=1e-12)
    end

    @testset "mortality routes mixed explicit and implicit elemental inventories" begin
        components = (
            P=singleton_plankton(;
                states=(carbon=:carbon, nitrogen=:nitrogen),
                reference_state=:carbon,
                composition=(phosphorus=:p2c,),
            ),
            DOC=Pool(:carbon),
            DON=Pool(:nitrogen),
            DOP=Pool(:phosphorus),
        )
        processes = (
            mortality=Mortality(
                Linear();
                plankton=:P,
                bindings=(rate=:mortality_rate,),
                products=Products((organic=(carbon=:DOC, nitrogen=:DON, phosphorus=:DOP),)),
            ),
        )
        parameter_definitions = (mortality_rate=Parameter(0.1), p2c=Parameter(0.1))
        model = Agate.Construction.construct(
            ModelDefinition(; components, processes, parameter_definitions)
        )
        test_tendencies(
            model,
            (P_1_carbon=10.0, P_1_nitrogen=2.0, DOC=0.0, DON=0.0, DOP=0.0),
            (P_1_carbon=-1.0, P_1_nitrogen=-0.2, DOC=1.0, DON=0.2, DOP=0.1),
        )
    end

    @testset "growth leaves independently prognostic elemental states unchanged" begin
        definition = ModelDefinition(;
            components=(
                P=singleton_plankton(;
                    states=(biomass=:carbon, reserve_n=:nitrogen), reference_state=:biomass
                ),
                DIC=Pool(:carbon),
            ),
            processes=(
                growth=Growth(;
                    plankton=:P,
                    reference_resource=:DIC,
                    bindings=(maximum_rate=:maximum_growth_rate,),
                    factors=(
                        carbon=NutrientResponse(
                            Monod();
                            resource=:DIC,
                            bindings=(half_saturation=:half_saturation,),
                        ),
                    ),
                ),
            ),
            parameter_definitions=(
                maximum_growth_rate=Parameter(0.5), half_saturation=Parameter(0.0)
            ),
        )
        model = Agate.Construction.construct(definition)
        test_tendencies(
            model,
            (DIC=10.0, P_1_biomass=2.0, P_1_reserve_n=0.3),
            (DIC=-1.0, P_1_biomass=1.0, P_1_reserve_n=0.0),
        )
    end

    @testset "mortality transfers every prognostic state" begin
        components = (
            P=singleton_plankton(;
                states=(carbon=:carbon, nitrogen=:nitrogen, chlorophyll=nothing),
                reference_state=:carbon,
            ),
            DOC=Pool(:carbon),
            DON=Pool(:nitrogen),
            PIC=Pool(:carbon),
        )
        state = (
            P_1_carbon=10.0,
            P_1_nitrogen=2.0,
            P_1_chlorophyll=1.0,
            DOC=0.0,
            DON=0.0,
            PIC=0.0,
        )
        expected = (
            P_1_carbon=-1.0,
            P_1_nitrogen=-0.2,
            P_1_chlorophyll=-0.1,
            DOC=1.0,
            DON=0.2,
            PIC=0.8,
        )

        # Match reference-state loss intensity (0.1). The quadratic case then
        # verifies that every state uses carbon intensity, not its own inventory squared.
        for (formulation, mortality_rate) in ((Linear(), 0.1), (Quadratic(), 0.01))
            mortality = Mortality(
                formulation;
                plankton=:P,
                couplings=(P=FluxCoupling(gains=(PIC=:mineral,)),),
                bindings=(rate=:mortality_rate,),
                products=Products((organic=(carbon=:DOC, nitrogen=:DON),)),
            )
            definition = ModelDefinition(;
                components,
                processes=(; mortality),
                parameter_definitions=(
                    mortality_rate=Parameter(mortality_rate), mineral=Parameter(0.8)
                ),
            )
            model = Agate.Construction.construct(definition)
            test_tendencies(model, state, expected)
        end
    end

    @testset "grazing transfers elemental states and removes physiological states" begin
        definition = ModelDefinition(;
            components=(
                P=singleton_plankton(;
                    states=(carbon=:carbon, nitrogen=:nitrogen, chlorophyll=nothing),
                    reference_state=:carbon,
                ),
                Z=singleton_plankton(;
                    states=(carbon=:carbon, nitrogen=:nitrogen), reference_state=:carbon
                ),
                DOC=Pool(:carbon),
                DON=Pool(:nitrogen),
                PIC=Pool(:carbon),
            ),
            processes=(
                grazing=Consumption(
                    PreferentialGrazing(; switching_exponent=2);
                    consumers=:Z,
                    resources=:P,
                    couplings=(P=FluxCoupling(gains=(PIC=:mineral,)),),
                    bindings=(
                        maximum_rate=:maximum_rate,
                        half_saturation=:half_saturation,
                        palatability=:palatability,
                        assimilation=:assimilation,
                    ),
                    unassimilated_products=Products((
                        organic=(carbon=:DOC, nitrogen=:DON),
                    )),
                ),
            ),
            parameter_definitions=(
                maximum_rate=Parameter(1.0),
                half_saturation=Parameter(10.0),
                palatability=Parameter(1.0),
                assimilation=Parameter(0.5),
                mineral=Parameter(0.8),
            ),
        )
        model = Agate.Construction.construct(definition)
        records = Agate.Introspection.realized_rate_records(model, Consumption)
        @test Set(record.participants.inventory for record in records) ==
            Set((:P_1_carbon, :P_1_nitrogen, :P_1_chlorophyll))
        @test count(
            record -> record.participants.inventory === record.participants.resource,
            records,
        ) == 1
        state = (
            P_1_carbon=10.0,
            P_1_nitrogen=2.0,
            P_1_chlorophyll=1.0,
            Z_1_carbon=2.0,
            Z_1_nitrogen=0.4,
            DOC=0.0,
            DON=0.0,
            PIC=0.0,
        )
        expected = (
            P_1_carbon=-1.0,
            P_1_nitrogen=-0.2,
            P_1_chlorophyll=-0.1,
            Z_1_carbon=0.5,
            Z_1_nitrogen=0.1,
            DOC=0.5,
            DON=0.1,
            PIC=0.8,
        )
        test_tendencies(model, state, expected)
    end
end

@testset "Grouped processes route heterogeneous elemental inventories" begin
    components = (
        P1=singleton_plankton(; states=(carbon=:carbon,), reference_state=:carbon),
        P2=singleton_plankton(;
            states=(carbon=:carbon,),
            reference_state=:carbon,
            composition=(nitrogen=:p2_n2c,),
        ),
        Z=singleton_plankton(;
            states=(carbon=:carbon, nitrogen=:nitrogen), reference_state=:carbon
        ),
        DIC=Pool(:carbon),
        DIN=Pool(:nitrogen),
        DOC=Pool(:carbon),
        DON=Pool(:nitrogen),
    )
    products = Products((organic=(carbon=:DOC, nitrogen=:DON),))
    build(process, parameter_definitions) = Agate.Construction.construct(
        ModelDefinition(;
            components,
            processes=(transfer=process,),
            parameter_definitions=merge((p2_n2c=Parameter(0.2),), parameter_definitions),
        ),
    )
    state = (
        P1_1=2.0,
        P2_1=3.0,
        Z_1_carbon=1.0,
        Z_1_nitrogen=0.1,
        DIC=10.0,
        DIN=10.0,
        DOC=0.0,
        DON=0.0,
    )

    growth = Growth(;
        plankton=(:P1, :P2),
        reference_resource=:DIC,
        additional_resources=(nitrogen=:DIN,),
        products,
        bindings=(maximum_rate=:growth_rate, product_fraction=:product_fraction),
    )
    test_tendencies(
        build(growth, (growth_rate=Parameter(0.5), product_fraction=Parameter(0.2))),
        state,
        (P1_1=0.8, P2_1=1.2, DIC=-2.5, DIN=-0.3, DOC=0.5, DON=0.06),
    )

    mortality = Mortality(
        Linear(); plankton=(:P1, :P2), products, bindings=(rate=:mortality_rate,)
    )
    test_tendencies(
        build(mortality, (mortality_rate=Parameter(0.1),)),
        state,
        (P1_1=-0.2, P2_1=-0.3, DOC=0.5, DON=0.06),
    )

    @test_throws r"fixed composition" build(
        Consumption(
            Linear();
            consumers=:Z,
            resources=(:P1, :P2),
            unassimilated_products=products,
            assimilation_basis=:consumer,
        ),
        (rate=Parameter(1.0), palatability=Parameter(1.0), assimilation=Parameter(0.5)),
    )
    grazing = Consumption(
        PreferentialGrazing();
        consumers=:Z,
        resources=(:P1, :P2),
        unassimilated_products=products,
    )
    test_tendencies(
        build(
            grazing,
            (
                maximum_rate=Parameter(1.0),
                half_saturation=Parameter(1.0),
                palatability=Parameter(1.0),
                assimilation=Parameter(0.5),
            ),
        ),
        state,
        (
            P1_1=-1 / 3,
            P2_1=-1 / 2,
            Z_1_carbon=5 / 12,
            Z_1_nitrogen=0.05,
            DOC=5 / 12,
            DON=0.05,
        ),
    )

    invalid = ModelDefinition(;
        components,
        processes=(
            transfer=Mortality(
                Linear(); plankton=(:P1, :P2), products=Products((organic=(carbon=:DOC,),))
            ),
        ),
        parameter_definitions=(p2_n2c=Parameter(0.2), mortality_rate=Parameter(0.1)),
    )
    test_construction_error(invalid, "product elements")
end

@testset "Implicit consumers require compatible source composition" begin
    components = (
        P=singleton_plankton(; states=(carbon=:carbon,), reference_state=:carbon),
        Z=singleton_plankton(;
            states=(carbon=:carbon,), reference_state=:carbon, composition=(nitrogen=:n2c,)
        ),
        POM=Pool(:carbon),
    )
    for (formulation, resource, preference, reason) in (
        (
            PreferentialGrazing(),
            :P,
            (palatability=Parameter(1.0),),
            "must have implicit :nitrogen",
        ),
        (
            HeterotrophicConsumption(),
            :POM,
            (substrate_preference=Parameter(1.0),),
            "balancing transfers",
        ),
    )
        definition = ModelDefinition(;
            components,
            processes=(uptake=Consumption(formulation; consumers=:Z, resources=resource),),
            parameter_definitions=merge(
                (
                    n2c=Parameter(0.2),
                    maximum_rate=Parameter(1.0),
                    half_saturation=Parameter(1.0),
                    assimilation=Parameter(0.5),
                ),
                preference,
            ),
        )
        @test occursin(
            reason, argument_error_message(() -> Agate.Construction.construct(definition))
        )
    end
end

@testset "Matched implicit grazing conserves C/N/P across size classes" begin
    components = (
        P=Plankton(;
            states=(carbon=:carbon,),
            reference_state=:carbon,
            size_structure=[1.0, 2.0],
            composition=(nitrogen=:prey_n2c, phosphorus=:prey_p2c),
        ),
        Z=Plankton(;
            states=(carbon=:carbon,),
            reference_state=:carbon,
            size_structure=[3.0, 4.0],
            composition=(nitrogen=:zoo_n2c, phosphorus=:zoo_p2c),
        ),
        DOC=Pool(:carbon),
        DON=Pool(:nitrogen),
        DOP=Pool(:phosphorus),
    )
    parameter_definitions = (
        prey_n2c=Parameter(0.2),
        zoo_n2c=Parameter(0.2),
        prey_p2c=Parameter(0.01),
        zoo_p2c=Parameter(0.01),
        palatability=Parameter(1.0),
        assimilation=Parameter(0.5),
    )
    products = Products((organic=(carbon=:DOC, nitrogen=:DON, phosphorus=:DOP),))
    state = (P_1=2.0, P_2=0.0, Z_1=1.0, Z_2=0.0, DOC=0.0, DON=0.0, DOP=0.0)

    for (formulation, rates, ingestion) in (
        (
            PreferentialGrazing(),
            (maximum_rate=Parameter(1.0), half_saturation=Parameter(1.0)),
            2 / 3,
        ),
        (
            IvlevGrazing(),
            (maximum_rate=Parameter(1.0), ivlev_coefficient=Parameter(0.5)),
            1 - exp(-1.0),
        ),
        (Linear(), (rate=Parameter(1.0),), 2.0),
    )
        definition = ModelDefinition(;
            components,
            processes=(
                grazing=Consumption(
                    formulation; consumers=:Z, resources=:P, unassimilated_products=products
                ),
            ),
            parameter_definitions=merge(parameter_definitions, rates),
        )
        model = Agate.Construction.construct(definition)
        # Exact transfers check all represented elements and avoid double counting.
        test_tendencies(
            model,
            state,
            (
                P_1=-ingestion,
                Z_1=ingestion / 2,
                DOC=ingestion / 2,
                DON=0.1 * ingestion,
                DOP=0.005 * ingestion,
            ),
        )

        records = Agate.Introspection.realized_rate_records(model, :grazing)
        links = [(r.participants.consumer, r.participants.resource) for r in records]
        @test sort(links) == [(:Z_1, :P_1), (:Z_1, :P_2), (:Z_2, :P_1), (:Z_2, :P_2)]

        diagnostics = diagnostic_at(model, state, (GrazingLoss, GrazingGain))
        @test keys(diagnostics) ==
            (:GrazingLoss_P_1, :GrazingLoss_P_2, :GrazingGain_Z_1, :GrazingGain_Z_2)
        @test all(isapprox.(values(diagnostics), (ingestion, 0, ingestion / 2, 0)))
        @test_throws ArgumentError Agate.Diagnostics.biogeochemical_diagnostics(
            model, HeterotrophicProduction
        )

        if formulation isa PreferentialGrazing
            one = Agate.Runtime.active_parameters(model; zoo_n2c=(:Z_2,))
            @test occursin(
                "consumer :Z_2",
                argument_error_message(
                    () -> Agate.Runtime.parameterized(model, [0.3]; active_parameters=one)
                ),
            )
            shared = Agate.Runtime.active_parameters(model; prey_n2c=true, zoo_n2c=true)
            # Matching the two diagonal pairs still leaves cross-class transfers unbalanced.
            @test_throws ArgumentError Agate.Runtime.parameterized(
                model, [0.2, 0.3, 0.2, 0.3]; active_parameters=shared
            )
            coordinated = Agate.Runtime.parameterized(
                model, fill(0.3, length(shared)); active_parameters=shared
            )
            split = (; state..., P_1=1.0, P_2=1.0, Z_1=0.5, Z_2=0.5)
            d = test_tendencies(coordinated, split, (DON=0.15 * ingestion,))
            carbon_loss = -(d.P_1 + d.P_2 + d.Z_1 + d.Z_2)
            @test d.DOC ≈ carbon_loss
            @test d.DON ≈ 0.3 * carbon_loss
            @test d.DOP ≈ 0.01 * carbon_loss
            test_construction_error(
                definition, "prey :P_2"; parameter_overrides=(prey_n2c=(P_2=0.3,),)
            )
        end
    end
end

@testset "Consumer composition determines retention and surplus" begin
    carbon = (states=(carbon=:carbon,), reference_state=:carbon)
    components = (
        P=Plankton(;
            carbon...,
            size_structure=[1.0, 2.0],
            composition=(nitrogen=:prey_ratio, silicon=:silica_ratio),
        ),
        Q=singleton_plankton(; carbon...),
        Z=singleton_plankton(; carbon..., composition=(nitrogen=:consumer_ratio,)),
        DOC=Pool(:carbon),
        DON=Pool(:nitrogen),
        bound=Pool(:nitrogen),
        opal=Pool(:silicon),
    )
    nitrogen = Agate.Processes.CoupledProduct(
        :DON; divert_to=:bound, fraction=:bound_fraction, losses=(DOC=:carbon_ratio,)
    )
    products = Products((organic=(; carbon=:DOC, nitrogen, silicon=:opal),))
    grazing = Consumption(
        Linear();
        consumers=:Z,
        resources=(:P, :Q),
        assimilation_basis=:consumer,
        unassimilated_products=products,
    )
    inputs = (
        rate=1.0,
        palatability=[1.0 0.0 1.0],
        assimilation=[0.5 0.5 0.0],
        prey_ratio=[0.3, 0.05],
        consumer_ratio=0.4,
        silica_ratio=0.1,
        bound_fraction=0.25,
        carbon_ratio=2.0,
    )
    definition = ModelDefinition(;
        components, processes=(; grazing), parameter_definitions=map(Parameter, inputs)
    )
    bgc = Agate.Construction.construct(definition)
    # P supplies 0.3 N, of which 0.2 is retained. A quarter of the surplus binds C.
    # Q supplies no N, so all of its ingested C goes to products.
    state = (P_1=1.0, P_2=1.0, Q_1=1.0, Z_1=1.0, DOC=0.0, DON=0.0, bound=0.0, opal=0.0)
    test_tendencies(
        bgc,
        state,
        (P_1=-1.0, P_2=0.0, Q_1=-1.0, Z_1=0.5, DOC=1.45, DON=0.075, bound=0.025, opal=0.1),
    )
    test_construction_error(
        definition, "P_1", "nitrogen", "Z_1"; parameter_overrides=(consumer_ratio=0.7,)
    )
    for (selection, value) in (
        ((palatability=((:Z_1, :P_2),),), 1.0),
        ((assimilation=((:Z_1, :P_1),),), 1.0),
        ((assimilation=((:Z_1, :Q_1),),), 0.1),
        ((consumer_ratio=(:Z_1,),), 0.7),
        ((prey_ratio=(:P_1,),), 0.1),
    )
        active = Agate.Runtime.active_parameters(bgc; selection...)
        @test_throws ArgumentError Agate.Runtime.parameterized(
            bgc, [value]; active_parameters=active
        )
    end
    @test_throws ArgumentError Consumption(
        Linear(); consumers=:Z, resources=:P, assimilation_basis=:consumer
    )
end
