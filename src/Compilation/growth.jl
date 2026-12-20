function _growth_rates(named::CanonicalProcess, context::CompileContext, participant)
    axis_positions = (plankton=participant.position,)
    rate_factors = _factor_ops(context, named, axis_positions)
    operands = (
        input_operand(context.layout, participant.tracer),
        parameter_operand(named.binding_refs.process.maximum_rate, context, axis_positions),
    )
    return RateOp(formulation(named.process), operands; factors=rate_factors), nothing
end

function _growth_rates(
    named::CanonicalProcess{<:Growth{GeiderPhotoacclimation}},
    context::CompileContext,
    participant,
)
    light = formulation(named)
    layout = context.layout
    state = PlanktonStateRef(participant.component, light.chlorophyll_state)
    chlorophyll = state_tracer(layout, state, participant.component_index)
    positions = (plankton=participant.position,)
    params = process_parameter_operands(named, context, positions)

    # Factors modify capacity inside the light response. Applying them to the
    # final rate would also suppress pigment relaxation during starvation.
    operands = (
        TupleOp(_factor_ops(context, named, positions)),
        input_operand(layout, participant.tracer),
        input_operand(layout, chlorophyll),
        input_operand(layout, light.driver),
        input_operand(layout, light.effective_driver),
        params.maximum_rate,
        params.alpha,
        params.minimum_chlorophyll_ratio,
        params.maximum_chlorophyll_ratio,
        params.acclimation_rate,
        params.minimum_par,
    )
    pigment = RateSpec(
        RateOp(GeiderRate{:chlorophyll}(), operands),
        (; plankton=participant.tracer, inventory=chlorophyll),
        (chlorophyll => Weight{1}(),),
    )
    return RateOp(GeiderRate{:carbon}(), operands), pigment
end

# Expose the capacity factors once per class for diagnostic selectors.
growth_factors(rate::RateOp) = rate.factors
growth_factors(rate::RateOp{GeiderRate{:carbon}}) = first(rate.operands).operands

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

"""Route growth to biomass and resources, with an independent pigment tendency when present."""
function process_rate_specs(
    named::CanonicalProcess{Process}, context::CompileContext
) where {Process<:Growth}
    layout = context.layout
    participants = _realize_participants(named.semantic_facts.plankton_states, layout)
    rates = RateSpec[]

    for participant in participants
        routes = Pair[]
        rate, pigment = _growth_rates(named, context, participant)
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
        roles = (; plankton=participant.tracer)
        if !isnothing(pigment)
            roles = (; roles..., inventory=participant.tracer)
        end
        push!(rates, RateSpec(rate, roles, Tuple(routes)))
        isnothing(pigment) || push!(rates, pigment)
    end
    return Tuple(rates)
end
