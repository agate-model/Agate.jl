function process_rates(
    named::CanonicalProcess{Process}, context::CompileContext
) where {Process<:NutrientUptake}
    process = named.process
    semantic_facts = named.semantic_facts
    layout = context.layout
    participants = _realize_participants((semantic_facts.target,), layout)
    reference_tracers = state_tracers(layout, semantic_facts.reference)
    resource = _scalar_component_target(layout, semantic_facts.resource)
    slots = named.binding_refs.process
    rates = RateSpec[]

    for participant in participants
        axis_positions = (plankton=participant.position,)
        operands = (
            input_operand(layout, resource),
            input_operand(layout, participant.tracer),
            input_operand(layout, reference_tracers[participant.component_index]),
            parameter_operand(slots.maximum_rate, context, axis_positions),
            parameter_operand(slots.half_saturation, context, axis_positions),
            parameter_operand(slots.minimum_quota, context, axis_positions),
            parameter_operand(slots.maximum_quota, context, axis_positions),
            parameter_operand(slots.hill, context, axis_positions),
        )
        rate = RateOp(formulation(process), operands)
        roles = (;
            plankton=reference_tracers[participant.component_index],
            resource,
            inventory=participant.tracer,
        )
        routes = (resource => Weight{-1}(), participant.tracer => Weight{1}())
        push!(rates, RateSpec(rate, roles, routes))
    end
    return Tuple(rates)
end
