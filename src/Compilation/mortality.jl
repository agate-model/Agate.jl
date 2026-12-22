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
                rate = _qualified_rate(
                    named,
                    context,
                    axis_positions,
                    binding_refs,
                    (tracer, participant.tracer),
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
