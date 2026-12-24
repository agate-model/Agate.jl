function _growth_rates(named::CanonicalProcess, context::CompileContext, participant)
    positions = (plankton=participant.position,)
    rate_factors = _factor_ops(context, named, positions)
    biomass = input_operand(context.layout, participant.tracer)
    refs = named.binding_refs.process
    maximum_rate = parameter_operand(refs.maximum_rate, context, positions)
    limit = named.process.rate_limit
    if isnothing(limit)
        operands = (biomass, maximum_rate)
        return RateOp(formulation(named), operands; factors=rate_factors), nothing
    end

    target = _scalar_component_target(context.layout, limit.resource)
    resource = input_operand(context.layout, target)
    parameters = map(values(named.binding_refs.rate_limit)) do ref
        return parameter_operand(ref, context, positions)
    end
    retained = if limit.rate_basis === :retained
        fraction = parameter_operand(refs.product_fraction, context, positions)
        (ComplementOp((fraction,)),)
    else
        ()
    end
    operands = (TupleOp(rate_factors), maximum_rate, resource, parameters..., retained...)
    capacity = FactorOp(formulation(limit), operands)
    return RateOp(formulation(named), (biomass, capacity)), nothing
end

function _growth_rates(
    named::CanonicalProcess{<:Growth{<:Photoacclimation}},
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
        (params[req.name] for req in parameter_requirements(light))...,
    )
    pigment = RateSpec(
        RateOp(PhotoacclimationRate{:chlorophyll_tendency}(light.formulation), operands),
        (; plankton=participant.tracer, inventory=chlorophyll),
        (chlorophyll => Weight{1}(),),
    )
    return RateOp(PhotoacclimationRate{:carbon}(light.formulation), operands), pigment
end

# Expose the capacity factors once per class for diagnostic selectors.
growth_factors(rate::RateOp) = rate.factors
# A limited rate carries its factors inside the specific growth operand.
function growth_factors(rate::RateOp{FactorizedGrowth,<:Tuple{Any,FactorOp}})
    capacity = last(rate.operands)
    return first(capacity.operands).operands
end
function growth_factors(rate::RateOp{<:PhotoacclimationRate{:carbon}})
    return first(rate.operands).operands
end

function _growth_source_response(named, rate, path)
    op = growth_factors(rate)[first(path)]
    length(path) == 1 && return op
    return compiled_subfactors(op, factors(named)[first(path)])[last(path)]
end

function _growth_resource_routes(
    named::CanonicalProcess, context::CompileContext, participant, rate
)
    process = named.process
    layout = context.layout
    routes = Pair[_scalar_component_target(layout, process.reference_resource) => Weight{
        -1
    }()]
    for (element, resource) in pairs(named.semantic_facts.withdrawals)
        operands = _material_ratio_operand(
            context, participant.component, element, participant.position
        )
        isempty(operands) && continue
        if resource isa Symbol
            push!(
                routes, _scalar_component_target(layout, resource) => Weight{-1}(operands)
            )
        else
            response = _growth_source_response(named, rate, resource.path)
            for (source_index, pool) in resource.sources
                share = FactorOp(
                    SourceShare{source_index}(response.formulation), response.operands
                )
                target = _scalar_component_target(layout, pool)
                push!(routes, target => Weight{-1}((operands..., share)))
            end
        end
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
        append!(routes, _growth_resource_routes(named, context, participant, rate))
        roles = (; plankton=participant.tracer)
        if !isnothing(pigment)
            roles = (; roles..., inventory=participant.tracer)
        end
        push!(rates, RateSpec(rate, roles, Tuple(routes)))
        isnothing(pigment) || push!(rates, pigment)
    end
    return Tuple(rates)
end
