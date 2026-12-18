function _mortality_rate(
    named::CanonicalProcess,
    binding_refs::NamedTuple,
    context::CompileContext,
    participant,
    tracer::Symbol,
    axis_positions::NamedTuple,
)
    operands = (
        input_operand(context.layout, tracer),
        input_operand(context.layout, participant.tracer),
        (
            parameter_operand(ref, context, axis_positions) for ref in values(binding_refs)
        )...,
    )
    rate_factors = _factor_ops(context, named, axis_positions)
    return RateOp(formulation(named), operands; factors=rate_factors)
end

function process_rate_specs(
    named::CanonicalProcess{Process}, context::CompileContext
) where {Process<:Mortality}
    layout = context.layout
    rates = RateSpec[]

    for reference in named.semantic_facts.plankton_states
        binding_refs = getproperty(named.binding_refs.process, reference.plankton)
        state_refs = getproperty(named.semantic_facts.state_sets, reference.plankton)
        materials = getproperty(named.semantic_facts.material_sources, reference.plankton)
        for participant in _realize_participants((reference,), layout)
            axis_positions = (plankton=participant.position,)
            for state_ref in state_refs
                tracer = state_tracer(layout, state_ref, participant.component_index)
                rate = _mortality_rate(
                    named, binding_refs, context, participant, tracer, axis_positions
                )
                participants = (; plankton=participant.tracer, inventory=tracer)
                routes = Pair[tracer => Weight{-1}()]
                if !isnothing(named.semantic_facts.product_targets)
                    for (element, source) in pairs(materials)
                        source.state === state_ref.state || continue
                        ratio = _material_ratio_operand(
                            context, participant.component, element, participant.position
                        )
                        append!(
                            routes,
                            _product_routes_for_element(
                                named,
                                named.semantic_facts.product_targets,
                                context,
                                element;
                                axis_positions,
                                suffix=ratio,
                            ),
                        )
                    end
                end
                push!(rates, RateSpec(rate, participants, Tuple(routes)))
            end
        end
    end
    return Tuple(rates)
end
