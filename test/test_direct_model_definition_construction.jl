using Oceananigans.Biogeochemistry:
    required_biogeochemical_auxiliary_fields, required_biogeochemical_tracers
using Test

using Agate.Components: Plankton, Pool
using Agate.Parameters:
    AllometricPalatability,
    BroadcastConsumerAcrossResources,
    ConstantDefault,
    ConstructionParameter,
    DerivedDefault,
    Parameter
using Agate.Construction: construct
using Agate.Introspection: plankton_diameters
using Agate.Diagnostics: process_terms
using Agate.Processes:
    Consumption,
    Growth,
    Light,
    LinearMortality,
    ModelDefinition,
    Mortality,
    NutrientResponse,
    Products,
    Smith,
    Monod,
    PreferentialGrazing,
    Q10,
    Temperature

@testset "Direct construction from ModelDefinition" begin
    definition = direct_npz_definition()
    bgc = construct(
        definition;
        grid=dummy_grid(Float64),
        parameter_overrides=(maximum_growth_rate=[3e-5],),
    )

    @test required_biogeochemical_tracers(bgc) == (:N, :P_1, :Z_1)
    @test required_biogeochemical_auxiliary_fields(bgc) == (:PAR,)
    @test bgc.parameters.maximum_growth_rate == [3e-5]
    @test bgc.parameters.alpha == [2e-6]
    @test bgc.parameters.maximum_predation_rate == [5e-5]
    @test plankton_diameters(bgc) == [1.0, 10.0]
    @test size(bgc.parameters.palatability_matrix) ==
        size(bgc.parameters.assimilation_matrix) ==
        (1, 1)
    args = (0.0, 0.0, 0.0, 0.0, 1.0, 0.1, 0.05, 100.0)
    tendencies = values(model_tendencies(bgc, args))
    @test all(isfinite, tendencies)
    @test isapprox(sum(tendencies), 0; atol=10 * eps(sum(abs, tendencies)))
end

@testset "Empty plankton groups in direct construction" begin
    for pfts in ((P=(small=[2.0],), Z=0), (P=0, Z=0))
        bgc = runtime_npz_model(; plankton_pfts=pfts)
        active_P = pfts.P !== 0
        tracers = active_P ? (:N, :D, :small_1) : (:N, :D)
        @test required_biogeochemical_tracers(bgc) == tracers
        @test required_biogeochemical_auxiliary_fields(bgc) == (active_P ? (:PAR,) : ())
        @test size(bgc.parameters.palatability_matrix) ==
            size(bgc.parameters.assimilation_matrix) ==
            (0, Int(active_P))
        @test isempty(process_terms(bgc, Agate.Diagnostics.Grazing))

        state = NamedTuple{tracers}(ntuple(_ -> 1.0, length(tracers)))
        auxiliary = active_P ? (PAR=100.0,) : (;)
        @test only(
            values(
                diagnostic_at(
                    bgc, state, Agate.Diagnostics.Remineralization; tracer=:D, auxiliary
                ),
            ),
        ) ≈ -1e-5
        if active_P
            @test only(
                values(diagnostic_at(bgc, state, Growth; tracer=:small_1, auxiliary))
            ) > 0
        else
            @test isempty(process_terms(bgc, Growth))
        end
        args = (0, 0, 0, 0, values(state)..., values(auxiliary)...)
        tendencies = model_tendencies(bgc, args; tracers)
        @test all(isfinite, values(tendencies))
        @test tendencies.D < 0
        @test isapprox(sum(values(tendencies)), 0; atol=1e-12)
    end
end

@testset "Pruned drivers preserve surviving input positions" begin
    plankton = Plankton(;
        states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[1.0]
    )
    components = (N=Pool(:nitrogen), P=plankton, Z=plankton)
    processes = (
        growth_P=Growth(;
            plankton=:P,
            reference_resource=:N,
            factors=(light=Light(Smith(); driver=:PAR),),
            bindings=(maximum_rate=:maximum_rate_P,),
        ),
        growth_Z=Growth(;
            plankton=:Z,
            reference_resource=:N,
            factors=(temperature=Temperature(Q10(); driver=:T),),
            bindings=(maximum_rate=:maximum_rate_Z,),
        ),
    )
    parameters = (
        maximum_rate_P=Parameter(1.0),
        maximum_rate_Z=Parameter(1.0),
        alpha=Parameter(0.1),
        q10=Parameter(2.0),
        reference_temperature=Parameter(20.0),
    )
    bgc = construct(
        ModelDefinition(; components, processes, parameters); plankton_pfts=(P=0,)
    )
    @test required_biogeochemical_auxiliary_fields(bgc) == (:T,)
    @test bgc(Val(:Z_1), 0, 0, 0, 0, 4.0, 1.0, 30.0) ≈ 2.0
end

@testset "Partial PFT overrides inherit unspecified groups" begin
    @test required_biogeochemical_tracers(
        runtime_npz_model(; plankton_pfts=(; P=(; small=[4.0])))
    ) == (:N, :D, :small_1, :Z_1, :Z_2)
    @test required_biogeochemical_tracers(runtime_npz_model(; plankton_pfts=(; Z=0))) ==
        (:N, :D, :P_1, :P_2)
    @test_throws ArgumentError runtime_npz_model(; plankton_pfts=(X=0,))
end

@testset "Process-local interaction defaults and modeled edges" begin
    components = (
        P1=Plankton(;
            states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[1.0]
        ),
        P2=Plankton(;
            states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[4.0]
        ),
        Z1=Plankton(;
            states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[10.0]
        ),
        Z2=Plankton(;
            states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[20.0]
        ),
    )
    common = (
        maximum_rate=:maximum_predation_rate,
        half_saturation=:half_saturation,
        palatability=:palatability_shared,
    )
    processes = (
        a=Consumption(
            PreferentialGrazing();
            consumers=:Z1,
            resources=:P1,
            bindings=(; common..., assimilation=:assimilation_other),
        ),
        b=Consumption(
            PreferentialGrazing();
            consumers=:Z2,
            resources=:P2,
            bindings=(; common..., assimilation=:assimilation_local),
        ),
    )
    parameters = (
        maximum_predation_rate=Parameter(1.0),
        half_saturation=Parameter(1.0),
        palatability_shared=Parameter(0.5),
        assimilation_other=Parameter(0.5),
        assimilation_local=Parameter(
            DerivedDefault(
                BroadcastConsumerAcrossResources(); deps=(; assimilation_efficiency=1)
            ),
        ),
        assimilation_efficiency=ConstructionParameter(0.5; axes=:plankton),
    )
    bgc = construct(
        ModelDefinition(; components, processes, parameters);
        parameter_overrides=(assimilation_efficiency=[0.0, 0.0, 0.6, 0.7],),
    )

    @test bgc.parameters.assimilation_local == fill(0.7, 1, 1)
    shared = Agate.Introspection.interaction_matrix(bgc, :palatability_shared)
    @test Set(shared.edges) == Set(((:Z1_1, :P1_1), (:Z2_1, :P2_1)))
    active = Agate.Runtime.active_parameters(bgc; palatability_shared=true)
    @test active.labels ==
        ("palatability_shared[Z1_1, P1_1]", "palatability_shared[Z2_1, P2_1]")
    @test active.values == [0.5, 0.5]
    @test_throws ArgumentError Agate.Runtime.active_parameters(
        bgc; palatability_shared=((:Z1_1, :P2_1),)
    )

    # A derived matrix can have a rectangular storage shape with only some
    # entries used by the equations. A shared trait feeds both live outputs.
    derived = merge(
        parameters,
        (
            palatability_shared=Parameter(
                DerivedDefault(
                    BroadcastConsumerAcrossResources(); deps=(; assimilation_efficiency=1)
                ),
            ),
        ),
    )
    definition = ModelDefinition(; components, processes, parameters=derived)
    function selected_traits(fixed=(;))
        return Agate.Construction.active_traits(
            definition;
            parameter_overrides=(; assimilation_efficiency=[0.0, 0.0, 0.6, 0.7], fixed...),
            trait_selection=(assimilation_efficiency=true,),
        )
    end
    traits = selected_traits()
    @test traits.labels == ("assimilation_efficiency.Z1_1", "assimilation_efficiency.Z2_1")
    @test traits.active_parameters.labels == (
        "assimilation_local[Z2_1, P2_1]",
        "palatability_shared[Z1_1, P1_1]",
        "palatability_shared[Z2_1, P2_1]",
    )
    @test Agate.Construction.realize_trait_parameters(traits, [0.6, 0.4]) == [0.4, 0.6, 0.4]
    fixed = selected_traits((; palatability_shared=0.5))
    @test fixed.labels == ("assimilation_efficiency.Z2_1",)
    @test Agate.Construction.realize_trait_parameters(fixed, [0.4]) == [0.4]
end

struct ProductFractionDefault end
function Agate.Parameters.derive_default(
    ::ProductFractionDefault, ::ModelDefinition, ::Any, params::NamedTuple
)
    return params.share
end

@testset "Multi-element products" begin
    components = (
        P=Plankton(;
            states=(carbon=:carbon,),
            reference_state=:carbon,
            size_structure=[1.0],
            composition=(nitrogen=:nitrogen_to_carbon,),
        ),
        DOC=Pool(:carbon),
        POC=Pool(:carbon),
        XOC=Pool(:carbon),
        DON=Pool(:nitrogen),
        PON=Pool(:nitrogen),
        XON=Pool(:nitrogen),
    )
    processes = (
        mortality_P=Mortality(
            LinearMortality();
            plankton=:P,
            bindings=(rate=:linear_mortality,),
            products=Products(
                (
                    DOM=(carbon=:DOC, nitrogen=:DON),
                    POM=(carbon=:POC, nitrogen=:PON),
                    XOM=(carbon=:XOC, nitrogen=:XON),
                );
                fractions=(POM=:POM_fraction, XOM=:XOM_fraction),
            ),
        ),
    )
    parameters = (
        linear_mortality=Parameter(ConstantDefault(1e-6)),
        share=ConstructionParameter(0.25),
        POM_fraction=Parameter(DerivedDefault(ProductFractionDefault(); deps=(:share,))),
        XOM_fraction=Parameter(DerivedDefault(ProductFractionDefault(); deps=(:share,))),
        nitrogen_to_carbon=Parameter(ConstantDefault(0.2)),
    )
    bgc = construct(
        ModelDefinition(; components, processes, parameters); grid=dummy_grid(Float64)
    )

    tracers = required_biogeochemical_tracers(bgc)
    state = Dict(tracer => (tracer === :P_1 ? 1.0 : 0.0) for tracer in tracers)
    args = (0.0, 0.0, 0.0, 0.0, (state[tracer] for tracer in tracers)...)
    tendency = model_tendencies(bgc, args; tracers)
    actual = (
        tendency.DOC,
        tendency.POC,
        tendency.XOC,
        tendency.DON,
        tendency.PON,
        tendency.XON,
        tendency.P_1,
    )
    expected = (0.5e-6, 0.25e-6, 0.25e-6, 0.1e-6, 0.05e-6, 0.05e-6, -1e-6)
    @test all(process_compiler_isapprox.(actual, expected))
    # Nitrogen held implicitly by carbon biomass closes at the declared N:C ratio.
    @test isapprox(
        sum((tendency.P_1, tendency.DOC, tendency.POC, tendency.XOC)), 0; atol=1e-18
    )
    @test isapprox(
        only(bgc.parameters.nitrogen_to_carbon) * tendency.P_1 +
        sum((tendency.DON, tendency.PON, tendency.XON)),
        0;
        atol=1e-18,
    )
    @test_throws ArgumentError construct(
        ModelDefinition(; components, processes, parameters);
        parameter_overrides=(POM_fraction=0.8, XOM_fraction=0.8),
    )

    active = Agate.Runtime.active_parameters(bgc; POM_fraction=true, XOM_fraction=true)
    @test_throws ArgumentError Agate.Runtime.parameterized(
        bgc, [0.8, 0.8]; active_parameters=active
    )
    traits = Agate.Construction.active_traits(
        ModelDefinition(; components, processes, parameters); trait_selection=(share=true,)
    )
    @test Agate.Construction.realize_trait_parameters(traits, [0.4]) == [0.4, 0.4]
    @test occursin(
        "product fractions",
        argument_error_message(
            () -> Agate.Construction.realize_trait_parameters(traits, [0.8])
        ),
    )
end
