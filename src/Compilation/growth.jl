function _growth_rate(
    named::CanonicalProcess, context::CompileContext, participant, scale_ref::Int
)
    axis_positions = (plankton=participant.position,)
    rate_factors = _factor_ops(context, named, axis_positions)
    operands = (
        input_operand(context.layout, participant.tracer),
        parameter_operand(scale_ref, context, axis_positions),
    )
    return RateOp(formulation(named.process), operands; factors=rate_factors)
end

function _growth_resource_routes(
    named::CanonicalProcess, context::CompileContext, participant
)
    process = named.process
    layout = context.layout
    routes = Pair[_scalar_component_target(layout, process.reference_resource) => Weight{
        -1
    }()]
    for (element, resource) in pairs(process.additional_resources)
        operands = _material_ratio_operand(
            context, participant.component, element, participant.position
        )
        isempty(operands) && continue
        push!(routes, _scalar_component_target(layout, resource) => Weight{-1}(operands))
    end
    return Tuple(routes)
end

"""Derive factorized growth rates and their biomass-gain and resource-loss routes."""
function process_rate_specs(
    named::CanonicalProcess{Process}, context::CompileContext
) where {Process<:Growth}
    layout = context.layout
    participants = _realize_participants(named.semantic_facts.plankton_states, layout)
    scale_ref = named.binding_refs.process.maximum_rate
    rates = RateSpec[]

    for participant in participants
        routes = Pair[]
        rate = _growth_rate(named, context, participant, scale_ref)
        product_targets = named.semantic_facts.product_targets
        if isnothing(product_targets)
            push!(routes, participant.tracer => Weight{1}())
        else
            axis_positions = (plankton=participant.position,)
            product_fraction = parameter_operand(
                named.binding_refs.process.product_fraction, context, axis_positions
            )
            retained_fraction = ComplementOp((product_fraction,))
            push!(routes, participant.tracer => Weight{1}((retained_fraction,)))
            for element in keys(first(values(product_targets)))
                ratio = _material_ratio_operand(
                    context, participant.component, element, participant.position
                )
                element !== named.semantic_facts.reference_element &&
                    isempty(ratio) &&
                    continue
                append!(
                    routes,
                    _product_routes_for_element(
                        named,
                        product_targets,
                        context,
                        element;
                        suffix=(product_fraction, ratio...),
                    ),
                )
            end
        end
        append!(routes, _growth_resource_routes(named, context, participant))
        push!(rates, RateSpec(rate, (; plankton=participant.tracer), Tuple(routes)))
    end
    return Tuple(rates)
end
