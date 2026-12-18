using Test

using Agate.Construction: construct
using Agate.Processes:
    Growth, Liebig, ModelDefinition, Monod, NutrientResponse, NutrientLimitation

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
    @test model_tendencies(model, quota_runtime_args()).P_1_carbon > 0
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
    incomplete = quota_uptake(:nitrogen, :DIN, (maximum_rate=:maximum_nitrogen_uptake,))
    test_construction_error(
        definition_with(; nitrogen_uptake=incomplete), "requires explicit bindings"
    )
end
