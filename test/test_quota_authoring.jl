using Test

using Agate.Construction: construct
using Agate.Processes:
    Growth,
    Liebig,
    ModelDefinition,
    Monod,
    NutrientResponse,
    NutrientLimitation,
    NutrientUptake,
    QuotaRegulatedMonod

@testset "Quota responses and uptake at construction" begin
    base = quota_definition()
    growth = base.processes.growth
    responses = growth.factors.nutrients.responses
    definition_with(; changes...) = ModelDefinition(;
        components=base.components,
        processes=merge(base.processes, (; changes...)),
        parameter_definitions=base.parameter_definitions,
    )
    growth_with(responses; additional_resources=(;)) = Growth(;
        plankton=:P,
        reference_resource=:DIC,
        additional_resources,
        bindings=growth.bindings,
        factors=(
            light=growth.factors.light,
            nutrients=NutrientLimitation(Liebig(); responses),
        ),
    )

    mixed = growth_with((
        nitrogen=NutrientResponse(
            Monod(); resource=:DIN, bindings=(half_saturation=:nitrogen_half_saturation,)
        ),
        phosphorus=responses.phosphorus,
    ))
    model = construct(definition_with(; growth=mixed))
    rates = model_tendencies(model, quota_runtime_args())
    @test rates.P_1_carbon > 0
    for depleted in ((DIN=0.0,), (P_1_phosphorus=0.005,))
        @test model_tendencies(model, quota_runtime_args(; depleted...)).P_1_carbon == 0
    end

    for (state, fragment) in (
        (:missing, "no state :missing"),
        (:carbon, "must differ from reference state :carbon"),
    )
        invalid = quota_response(state, :minimum_nitrogen_quota, :maximum_nitrogen_quota)
        test_construction_error(
            definition_with(; growth=growth_with((; responses..., nitrogen=invalid))),
            "quota response variable state",
            fragment,
        )
    end
    conflicting = growth_with(responses; additional_resources=(nitrogen=:DIN,))
    test_construction_error(
        definition_with(; growth=conflicting),
        "additional_resources",
        "implicit composition elements",
    )

    bindings = base.processes.nitrogen_uptake.bindings
    test_construction_error(
        definition_with(; nitrogen_uptake=quota_uptake(:nitrogen, :PO4, bindings)),
        "element :phosphorus",
        "expected :nitrogen",
    )

    # Standalone uptake can use local names. Shared parameters need explicit bindings.
    uptake = NutrientUptake(
        QuotaRegulatedMonod(); plankton=:P, target_state=:nitrogen, resource=:DIN
    )
    uptake_only(processes) = ModelDefinition(;
        components=base.components,
        processes,
        parameter_definitions=map(name -> base.parameter_definitions[name], bindings),
    )
    single = construct(uptake_only((; uptake)))
    without_light = Base.front(quota_runtime_args())
    @test model_tendencies(single, without_light).DIN == rates.DIN < 0
    test_construction_error(
        uptake_only((; uptake, other=uptake)), "bind every shared use explicitly"
    )
end
