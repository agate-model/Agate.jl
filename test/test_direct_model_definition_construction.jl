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
        bgc = npzd_model(; plankton_pfts=pfts)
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
    parameter_definitions = (
        maximum_rate_P=Parameter(1.0),
        maximum_rate_Z=Parameter(1.0),
        alpha=Parameter(0.1),
        q10=Parameter(2.0),
        reference_temperature=Parameter(20.0),
    )
    bgc = construct(
        ModelDefinition(; components, processes, parameter_definitions);
        plankton_pfts=(P=0,),
    )
    @test required_biogeochemical_auxiliary_fields(bgc) == (:T,)
    @test bgc(Val(:Z_1), 0, 0, 0, 0, 4.0, 1.0, 30.0) ≈ 2.0
end

@testset "Partial PFT overrides inherit unspecified groups" begin
    @test required_biogeochemical_tracers(
        npzd_model(; plankton_pfts=(; P=(; small=[4.0])))
    ) == (:N, :D, :small_1, :Z_1, :Z_2)
    @test required_biogeochemical_tracers(npzd_model(; plankton_pfts=(; Z=0))) ==
        (:N, :D, :P_1, :P_2)
    @test_throws ArgumentError npzd_model(; plankton_pfts=(X=0,))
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
    parameter_definitions = (
        maximum_predation_rate=Parameter(1.0),
        half_saturation=Parameter(1.0),
        palatability_shared=Parameter(0.5),
        assimilation_other=Parameter(0.5),
        assimilation_local=Parameter(
            DerivedDefault(
                BroadcastConsumerAcrossResources(); deps=(:assimilation_efficiency,)
            ),
        ),
        assimilation_efficiency=ConstructionParameter(0.5; axes=:consumer),
    )
    bgc = construct(
        ModelDefinition(; components, processes, parameter_definitions);
        parameter_overrides=(assimilation_efficiency=[0.7],),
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
        parameter_definitions,
        (
            palatability_shared=Parameter(
                DerivedDefault(
                    BroadcastConsumerAcrossResources(); deps=(:assimilation_efficiency,)
                ),
            ),
        ),
    )
    definition = ModelDefinition(; components, processes, parameter_definitions=derived)
    function select_derived_inputs(overrides=(;))
        bgc = construct(
            definition;
            parameter_overrides=(; assimilation_efficiency=[0.6, 0.7], overrides...),
        )
        return Agate.Runtime.active_parameters(bgc; assimilation_efficiency=true)
    end
    derived = select_derived_inputs()
    @test derived.labels == ("assimilation_efficiency.Z1_1", "assimilation_efficiency.Z2_1")
    @test derived.runtime_parameters.labels == (
        "assimilation_local[Z2_1, P2_1]",
        "palatability_shared[Z1_1, P1_1]",
        "palatability_shared[Z2_1, P2_1]",
    )
    @test Agate.Runtime.realize_parameters(derived, [0.6, 0.4]) == [0.4, 0.6, 0.4]
    fixed = select_derived_inputs((; palatability_shared=0.5))
    @test fixed.labels == ("assimilation_efficiency.Z2_1",)
    @test Agate.Runtime.realize_parameters(fixed, [0.4]) == [0.4]
end

@testset "Mixed scalar and indexed product fractions" begin
    components = (
        P=nitrogen_plankton([1.0, 2.0]),
        DON=Pool(:nitrogen),
        PON=Pool(:nitrogen),
        XON=Pool(:nitrogen),
    )
    destinations = (solid=:PON, dissolved=:DON, other=:XON)
    fractions = (other=:fixed, solid=:share)
    for fraction_axes in ((unknown=:plankton,), (dissolved=:plankton,), (solid=:consumer,))
        @test_throws ArgumentError Products(destinations; fractions, fraction_axes)
    end
    products = Products(destinations; fractions, fraction_axes=(solid=:plankton,))
    mortality = Mortality(LinearMortality(); plankton=:P, products)
    definition = ModelDefinition(;
        components,
        processes=(; mortality),
        parameter_definitions=(
            rate=Parameter([0.5, 1.0]), fixed=Parameter(0.25), share=Parameter(0.5)
        ),
    )
    model = construct(definition; parameter_overrides=(share=(P_2=0.75,),))
    @test model.parameters.fixed == 0.25
    @test model.parameters.share == [0.5, 0.75]
    state = (P_1=2.0, P_2=3.0, PON=0.0, DON=0.0, XON=0.0)
    test_tendencies(model, state, (P_1=-1.0, P_2=-3.0, PON=2.75, DON=0.25, XON=1.0))
    test_tendencies(
        model, (P_1=0.0, P_2=3.0, PON=0.0, DON=0.0, XON=0.0), (PON=2.25, DON=0.0, XON=0.75)
    )
    active = Agate.Runtime.active_parameters(model; share=(:P_2,))
    update(p) = Agate.Runtime.parameterized(model, p; active_parameters=active)
    problem(p) = Agate.Runtime.ode_problem(model, state, 1.0; p, active_parameters=active)
    expected = (P_1=-1.0, P_2=-3.0, PON=1.25, DON=1.75, XON=1.0)
    test_tendencies(update([0.25]), state, expected)
    prob = problem([0.25])
    du = similar(prob.u0)
    prob.f(du, prob.u0, prob.p, 0.0)
    @test du == [expected[t] for t in required_biogeochemical_tracers(model)]

    # Only P_2 is active. Its share must still leave room for the fixed 0.25.
    build(p) = construct(definition; parameter_overrides=(share=(P_2=only(p),),))
    for apply in (build, update, problem)
        @test_throws r"mortality.*P_2.*1\.05" apply([0.80])
        for value in (-0.1, 1.1, Inf, NaN)
            @test_throws "unit_interval" apply([value])
        end
    end

    # Z shares the parameter but has no fixed fraction in its own split.
    z_products = Products(
        (solid=:PON, dissolved=:DON);
        fractions=(solid=:share,),
        fraction_axes=(solid=:plankton,),
    )
    z_loss = Mortality(
        LinearMortality(); plankton=:Z, bindings=(rate=:z_rate,), products=z_products
    )
    shared = ModelDefinition(;
        components=(; Z=nitrogen_plankton([4.0]), components...),
        processes=(; mortality, z_loss),
        parameter_definitions=(;
            definition.parameter_definitions..., z_rate=Parameter(1.0)
        ),
    )
    overrides = (share=(P_2=0.75, Z_1=1.0, P_1=0.5),)
    test_tendencies(
        construct(shared; parameter_overrides=overrides),
        (; state..., Z_1=2.0),
        (PON=4.75, DON=0.25, XON=1.0, Z_1=-2.0),
    )

    growth = Growth(; plankton=:P, reference_resource=:DON, products)
    @test_throws "scalar product fractions" Agate.Processes.canonicalize_model(
        ModelDefinition(; components, processes=(; growth))
    )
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
    parameter_definitions = (
        linear_mortality=Parameter(ConstantDefault(1e-6)),
        share=ConstructionParameter(0.25),
        POM_fraction=Parameter(DerivedDefault(ProductFractionDefault(); deps=(:share,))),
        XOM_fraction=Parameter(DerivedDefault(ProductFractionDefault(); deps=(:share,))),
        nitrogen_to_carbon=Parameter(ConstantDefault(0.2)),
    )
    bgc = construct(
        ModelDefinition(; components, processes, parameter_definitions);
        grid=dummy_grid(Float64),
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
        ModelDefinition(; components, processes, parameter_definitions);
        parameter_overrides=(POM_fraction=0.8, XOM_fraction=0.8),
    )

    active = Agate.Runtime.active_parameters(bgc; POM_fraction=true, XOM_fraction=true)
    @test_throws ArgumentError Agate.Runtime.parameterized(
        bgc, [0.8, 0.8]; active_parameters=active
    )
    derived = Agate.Runtime.active_parameters(bgc; share=true)
    @test Agate.Runtime.realize_parameters(derived, [0.4]) == [0.4, 0.4]
    @test occursin(
        "product fractions",
        argument_error_message(() -> Agate.Runtime.realize_parameters(derived, [0.8])),
    )
end
