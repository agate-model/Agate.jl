using ForwardDiff

using Agate.Construction: construct
using Agate.Diagnostics: NutrientLimitation, QuotaResponse
using Agate.Library.Nutrients: monod_limitation, quota_uptake_regulation

@testset "State-aware quota compilation" begin
    definition = quota_definition()
    bgc = construct(definition)
    args = quota_runtime_args()
    @test isfinite(@inferred(bgc(Val(:P_1_carbon), args...)))
    @test length(bgc.parameters.minimum_nitrogen_quota) == 2
    bgc32 = construct(definition; scalar_type=Float32)
    args32 = map(x -> x isa AbstractFloat ? Float32(x) : x, quota_runtime_args())
    @test bgc32(Val(:P_1_carbon), args32...) isa Float32

    tendency = model_tendencies(bgc, args)
    for (external, states) in (
        (:DIC, (:P_1_carbon, :P_2_carbon)),
        (:DIN, (:P_1_nitrogen, :P_2_nitrogen)),
        (:PO4, (:P_1_phosphorus, :P_2_phosphorus)),
    )
        transfer_values = (
            getproperty(tendency, external), (getproperty(tendency, s) for s in states)...
        )
        @test sum(transfer_values) == 0
        @test first(transfer_values) == -transfer_values[2]
    end
    @test all(>(0), (tendency.P_1_carbon, tendency.P_1_nitrogen, tendency.P_1_phosphorus))
    reference = 1.0
    for (state, internal, maximum_rate, half_saturation, minimum, maximum) in (
        (:P_1_nitrogen, 0.1, 0.1, 0.2, 0.05, 0.2),
        (:P_1_phosphorus, 0.01, 0.01, 0.02, 0.005, 0.02),
    )
        expected =
            maximum_rate *
            reference *
            monod_limitation(1.0, half_saturation) *
            quota_uptake_regulation(internal, reference, minimum, maximum, 2.0)
        @test isapprox(getproperty(tendency, state), expected)
    end

    no_external = model_tendencies(bgc, quota_runtime_args(; DIN=0.0, PO4=0.0))
    @test (no_external.P_1_nitrogen, no_external.P_1_phosphorus) == (0, 0)
    @test no_external.P_1_carbon > 0
    for (kwargs, state) in (
        ((P_1_nitrogen=0.05, P_1_phosphorus=0.015), :P_1_carbon),
        ((P_1_nitrogen=0.2,), :P_1_nitrogen),
    )
        @test getproperty(model_tendencies(bgc, quota_runtime_args(; kwargs...)), state) ==
            0
    end

    light = Agate.Processes.factor_value(Agate.Processes.Smith(), 100.0, 0.5, 0.05)
    droop = Agate.Processes.NormalizedDroop()
    for (nitrogen, phosphorus) in ((0.075, 0.019), (0.19, 0.008))
        input = quota_runtime_args(; P_1_nitrogen=nitrogen, P_1_phosphorus=phosphorus)
        quotas = (
            Agate.Processes.factor_value(droop, nitrogen, 1.0, 0.05, 0.2),
            Agate.Processes.factor_value(droop, phosphorus, 1.0, 0.005, 0.02),
        )
        limitation = Agate.Processes.factor_value(Agate.Processes.Liebig(), quotas)
        @test model_tendencies(bgc, input).P_1_carbon ≈ 0.5 * light * limitation
        factors = diagnostic_at(
            bgc,
            input[5:(end - 1)],
            (NutrientLimitation, QuotaResponse);
            tracer=:P_1_carbon,
            auxiliary=(PAR=input[end],),
        )
        @test factors.NutrientLimitation_growth_P_1_carbon_nutrients ≈ limitation
        @test factors.QuotaResponse_growth_P_1_carbon_nutrients_nitrogen ≈ quotas[1]
        @test factors.QuotaResponse_growth_P_1_carbon_nutrients_phosphorus ≈ quotas[2]
    end

    zero_biomass = model_tendencies(
        bgc, quota_runtime_args(; P_1_carbon=0.0, P_1_nitrogen=0.1, P_1_phosphorus=0.01)
    )
    @test all(isfinite, values(zero_biomass)) && all(iszero, values(zero_biomass))
    @test only(
        diagnostic_at(
            bgc,
            args[5:(end - 1)],
            :nitrogen_uptake;
            tracer=:P_1_nitrogen,
            auxiliary=(PAR=args[end],),
        ),
    ) ≈ tendency.P_1_nitrogen
    # Nitrogen uptake per carbon, including the absent-biomass convention.
    selection = (tracer=:P_1_nitrogen, normalize_by=:P_1_carbon, auxiliary=(PAR=args[end],))
    for (carbon, expected) in ((2.0, (0.1 / 1.2) * (1 - (1 / 3)^2)), (0.0, 0.0))
        input = quota_runtime_args(; P_1_carbon=carbon, P_1_nitrogen=0.2)
        uptake = diagnostic_at(
            bgc, input[5:(end - 1)], Agate.Processes.NutrientUptake; selection...
        )
        @test only(uptake) ≈ expected
        @test model_tendencies(bgc, input).P_1_nitrogen ≈ expected * carbon
    end
    @test_throws ArgumentError diagnostic_at(
        bgc,
        args[5:(end - 1)],
        :nitrogen_uptake;
        tracer=:P_1_nitrogen,
        specific=true,
        auxiliary=(PAR=args[end],),
    )
    @test_throws ArgumentError diagnostic_at(
        bgc,
        args[5:(end - 1)],
        :nitrogen_uptake;
        tracer=:P_2_nitrogen,
        normalize_by=:P_1_carbon,
        auxiliary=(PAR=args[end],),
    )
    carbon_growth(nitrogen) = bgc(
        Val(:P_1_carbon),
        quota_runtime_args(; P_1_nitrogen=nitrogen, P_1_phosphorus=0.018)...,
    )
    derivative = ForwardDiff.derivative(carbon_growth, 0.075)
    @test isfinite(derivative) && derivative > 0
end

@testset "Hybrid explicit and implicit elemental growth" begin
    components = merge(
        quota_components(),
        (
            P=Agate.Components.Plankton(;
                size_structure=[1.0],
                states=(carbon=:carbon, nitrogen=:nitrogen),
                reference_state=:carbon,
                composition=(phosphorus=:phosphorus_to_carbon,),
            ),
        ),
    )
    quota = quota_processes()
    growth = Agate.Processes.Growth(;
        plankton=:P,
        reference_resource=:DIC,
        additional_resources=(phosphorus=:PO4,),
        bindings=quota.growth.bindings,
        factors=(
            nutrients=Agate.Processes.NutrientLimitation(
                Agate.Processes.Liebig();
                responses=(
                    nitrogen=quota.growth.factors.nutrients.responses.nitrogen,
                    phosphorus=Agate.Processes.NutrientResponse(
                        Agate.Processes.Monod();
                        resource=:PO4,
                        bindings=(half_saturation=:phosphorus_half_saturation,),
                    ),
                ),
            ),
        ),
    )
    parameter_definitions = (
        maximum_growth_rate=Agate.Parameters.Parameter(0.5),
        phosphorus_to_carbon=Agate.Parameters.Parameter(0.1),
        phosphorus_half_saturation=Agate.Parameters.Parameter(0.0),
        minimum_nitrogen_quota=Agate.Parameters.Parameter(0.1),
        maximum_nitrogen_quota=Agate.Parameters.Parameter(0.2),
        maximum_nitrogen_uptake=Agate.Parameters.Parameter(0.2),
        nitrogen_half_saturation=Agate.Parameters.Parameter(0.0),
        nitrogen_uptake_hill=Agate.Parameters.Parameter(1.0),
    )
    bgc = construct(
        Agate.Processes.ModelDefinition(;
            components,
            processes=(growth=growth, nitrogen_uptake=quota.nitrogen_uptake),
            parameter_definitions,
        ),
    )

    growth_rate, uptake_rate = 2 / 3, 0.2
    test_tendencies(
        bgc,
        (DIC=10.0, DIN=10.0, PO4=10.0, P_1_carbon=2.0, P_1_nitrogen=0.3),
        (
            DIC=-growth_rate,
            DIN=-uptake_rate,
            PO4=-0.1 * growth_rate,
            P_1_carbon=growth_rate,
            P_1_nitrogen=uptake_rate,
        ),
    )
end

@testset "Realized quota ordering" begin
    test_construction_error(
        quota_definition(),
        "process :growth",
        "maximum_nitrogen_quota",
        "minimum_nitrogen_quota",
        "0.04";
        parameter_overrides=(maximum_nitrogen_quota=[0.04, 0.2],),
    )

    plankton(d) = Agate.Components.Plankton(;
        states=(carbon=:carbon, nitrogen=:nitrogen),
        reference_state=:carbon,
        size_structure=[d],
    )
    components = (DIN=Agate.Components.Pool(:nitrogen), P1=plankton(1.0), P2=plankton(2.0))
    common = (
        maximum_rate=:rate,
        half_saturation=:half_saturation,
        minimum_quota=:minimum_quota,
        hill=:hill,
    )
    uptake(P, maximum) =
        quota_uptake(:nitrogen, :DIN, (; common..., maximum_quota=maximum); plankton=P)
    definition = Agate.Processes.ModelDefinition(;
        components,
        processes=(P1=uptake(:P1, :maximum_P1), P2=uptake(:P2, :maximum_P2)),
        parameter_definitions=(
            rate=Agate.Parameters.Parameter(1.0),
            half_saturation=Agate.Parameters.Parameter(1.0),
            minimum_quota=Agate.Parameters.Parameter(0.1),
            maximum_P1=Agate.Parameters.Parameter(0.2),
            maximum_P2=Agate.Parameters.Parameter(0.4),
            hill=Agate.Parameters.Parameter(1.0),
        ),
    )
    valid = (minimum_quota=[0.1, 0.3], maximum_P1=[0.2], maximum_P2=[0.4])
    bgc = construct(definition; parameter_overrides=valid)
    for upper in (0.2, 0.3)
        test_construction_error(
            definition,
            "P2_1",
            "maximum_P2",
            "minimum_quota";
            parameter_overrides=(; valid..., maximum_P2=[upper]),
        )
    end
    # The unselected bound still constrains a single active entry.
    lower_only = Agate.Runtime.active_parameters(bgc; minimum_quota=(:P2_1,))
    @test_nowarn Agate.Runtime.parameterized(bgc, [0.35]; active_parameters=lower_only)
    @test_throws ArgumentError Agate.Runtime.parameterized(
        bgc, [0.4]; active_parameters=lower_only
    )
    tighter = construct(definition; parameter_overrides=(; valid..., maximum_P2=[0.34]))
    @test_throws r"P2_1.*maximum_P2" Agate.Runtime.parameterized(
        tighter, [0.35]; active_parameters=lower_only
    )
    @test_throws r"P2_1.*maximum_P2" Agate.Runtime.ode_problem(
        tighter,
        zeros(length(Agate.Introspection.tracer_names(tighter))),
        1.0;
        p=[0.35],
        active_parameters=lower_only,
    )
    active = Agate.Runtime.active_parameters(
        bgc; minimum_quota=(:P2_1,), maximum_P2=(:P2_1,)
    )
    @test_throws ArgumentError Agate.Runtime.parameterized(
        bgc, [0.5, 0.4]; active_parameters=active
    )
end
