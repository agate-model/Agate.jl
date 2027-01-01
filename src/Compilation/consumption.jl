function _consumption_rate(
    formulation::Union{PreferentialGrazing,IvlevGrazing},
    binding_refs,
    context::CompileContext,
    named::CanonicalProcess,
    inventory::Symbol,
    reference_resource::Symbol,
    consumer::Symbol,
    axis_positions::NamedTuple,
    shared_operands::Tuple,
)
    @nospecialize shared_operands
    inventory_operand = input_operand(context.layout, inventory)
    response = if formulation isa IvlevGrazing
        binding_refs.ivlev_coefficient
    else
        binding_refs.half_saturation
    end
    common_operands = (
        input_operand(context.layout, consumer),
        parameter_operand(binding_refs.maximum_rate, context, axis_positions),
        parameter_operand(response, context, axis_positions),
        parameter_operand(binding_refs.palatability, context, axis_positions),
        shared_operands...,
    )
    reference_operands =
        if formulation isa IvlevGrazing || formulation.switching_exponent == 1
            ()
        else
            (input_operand(context.layout, reference_resource),)
        end
    operands = (inventory_operand, reference_operands..., common_operands...)
    rate_factors = _factor_ops(context, named, axis_positions)
    return RateOp(formulation, operands; factors=rate_factors)
end

function _consumption_rate(
    formulation::LinearGrazing,
    binding_refs,
    context::CompileContext,
    named::CanonicalProcess,
    inventory::Symbol,
    _reference_resource::Symbol,
    consumer::Symbol,
    axis_positions::NamedTuple,
    _shared_operands::Tuple,
)
    operands = (
        input_operand(context.layout, inventory),
        input_operand(context.layout, consumer),
        parameter_operand(binding_refs.rate, context, axis_positions),
        parameter_operand(binding_refs.palatability, context, axis_positions),
    )
    rate_factors = _factor_ops(context, named, axis_positions)
    return RateOp(formulation, operands; factors=rate_factors)
end

function _consumption_rate(
    formulation::HeterotrophicConsumption,
    binding_refs,
    context::CompileContext,
    named::CanonicalProcess,
    consumer::Symbol,
    resource::Symbol,
    axis_positions::NamedTuple,
    shared_operands::Tuple,
)
    operands = (
        input_operand(context.layout, resource),
        input_operand(context.layout, consumer),
        parameter_operand(binding_refs.maximum_rate, context, axis_positions),
        parameter_operand(binding_refs.half_saturation, context, axis_positions),
        parameter_operand(binding_refs.substrate_preference, context, axis_positions),
        shared_operands...,
    )
    rate_factors = _factor_ops(context, named, axis_positions)
    return RateOp(formulation, operands; factors=rate_factors)
end

function _living_consumption_rates!(
    rates,
    named::CanonicalProcess,
    context::CompileContext,
    consumer,
    resource,
    binding_refs,
    axis_positions,
    shared_operands::Tuple,
)
    @nospecialize shared_operands
    layout = context.layout
    state_refs = getproperty(named.semantic_facts.resource_state_sets, resource.component)
    source_materials = getproperty(
        named.semantic_facts.resource_element_states, resource.component
    )
    consumer_element_states = getproperty(
        named.semantic_facts.consumer_element_states, consumer.component
    )
    consumer_implicit = getproperty(context.definition.composition_refs, consumer.component)
    assimilation = parameter_operand(binding_refs.assimilation, context, axis_positions)

    for state_ref in state_refs
        resource_tracer = state_tracer(layout, state_ref, resource.component_index)
        rate = _consumption_rate(
            named.process.formulation,
            binding_refs,
            context,
            named,
            resource_tracer,
            resource.tracer,
            consumer.tracer,
            axis_positions,
            shared_operands,
        )
        routes = Pair[resource_tracer => Weight{-1}()]
        if resource_tracer === resource.tracer
            _append_flux_coupling!(
                routes, named, context, resource.component, axis_positions
            )
        end

        for (element, source) in pairs(source_materials)
            source.state === state_ref.state || continue
            ratio = _material_ratio_operand(
                context, resource.component, element, resource.position
            )
            # A fixed-composition consumer gains its implicit elements with the
            # reference state. Route prey-only elements to products in full.
            if named.process.assimilation_basis === :consumer && !isempty(ratio)
                required = _material_ratio_operand(
                    context, consumer.component, element, consumer.position
                )
                surplus = if isempty(required)
                    ratio
                else
                    (ResidualOp(only(ratio), (assimilation, only(required))),)
                end
                _append_element_routes!(
                    routes, named, context, element, surplus, axis_positions
                )
                continue
            end
            if !hasproperty(consumer_implicit, element)
                consumer_inventory = getproperty(consumer_element_states, element)
                consumer_tracer = state_tracer(
                    layout, consumer_inventory, consumer.component_index
                )
                push!(routes, consumer_tracer => Weight{1}((assimilation, ratio...)))
            end
            _append_element_routes!(
                routes,
                named,
                context,
                element,
                (ComplementOp((assimilation,)), ratio...),
                axis_positions,
            )
        end
        participants = (;
            consumer=consumer.tracer, resource=resource.tracer, inventory=resource_tracer
        )
        push!(rates, RateSpec(rate, participants, Tuple(routes)))
    end
    return nothing
end

function _heterotrophic_consumption_rates!(
    rates,
    named::CanonicalProcess,
    context::CompileContext,
    consumer,
    resource,
    binding_refs,
    axis_positions,
    shared_operands::Tuple,
)
    layout = context.layout
    rate = _consumption_rate(
        named.process.formulation,
        binding_refs,
        context,
        named,
        consumer.tracer,
        resource.tracer,
        axis_positions,
        shared_operands,
    )
    assimilation = parameter_operand(binding_refs.assimilation, context, axis_positions)
    consumer_element_states = getproperty(
        named.semantic_facts.consumer_element_states, consumer.component
    )
    consumer_inventory = getproperty(
        consumer_element_states, named.semantic_facts.reference_element
    )
    consumer_tracer = state_tracer(layout, consumer_inventory, consumer.component_index)
    routes = Pair[
        resource.tracer => Weight{-1}(), consumer_tracer => Weight{1}((assimilation,))
    ]
    _append_flux_coupling!(routes, named, context, resource.component, axis_positions)
    _append_element_routes!(
        routes,
        named,
        context,
        named.semantic_facts.reference_element,
        (ComplementOp((assimilation,)),),
        axis_positions,
    )
    participants = (;
        consumer=consumer.tracer, resource=resource.tracer, inventory=resource.tracer
    )
    push!(rates, RateSpec(rate, participants, Tuple(routes)))
    return nothing
end

function _shared_consumption_operands(
    formulation::Union{PreferentialGrazing,IvlevGrazing},
    consumer,
    resources,
    binding_refs,
    context::CompileContext,
)
    layout = context.layout
    reference_resources = ntuple(length(resources)) do i
        return input_operand(layout, resources[i].tracer)
    end
    palatabilities = ntuple(length(resources)) do i
        return parameter_operand(
            binding_refs.palatability,
            context,
            (consumer=consumer.position, resource=resources[i].position),
        )
    end
    # Keep consumer-level prey reductions as scalar IR nodes. Materializing the full
    # evaluated prey/palatability tuples in every edge rate causes generated-code
    # growth to become pathological for richer food webs.
    total_palatable_biomass = ProductPowerSumOp{1}(reference_resources, palatabilities)
    formulation isa IvlevGrazing && return (total_palatable_biomass,)
    threshold = if hasproperty(binding_refs, :minimum_prey)
        (parameter_operand(binding_refs.minimum_prey, context, (consumer=consumer.position,)),)
    else
        ()
    end
    formulation.switching_exponent == 1 && return (total_palatable_biomass, threshold...)
    switching_weight_sum = ProductPowerSumOp{formulation.switching_exponent}(
        reference_resources, palatabilities
    )
    return (total_palatable_biomass, switching_weight_sum, threshold...)
end

function _shared_consumption_operands(
    ::LinearGrazing, consumer, resources, binding_refs, context::CompileContext
)
    return ()
end

function _shared_consumption_operands(
    ::HeterotrophicConsumption, consumer, resources, binding_refs, context::CompileContext
)
    layout = context.layout
    resource_operands = Tuple(
        input_operand(layout, resource.tracer) for resource in resources
    )
    substrate_affinities = Tuple(
        begin
            axis_positions = (consumer=consumer.position, resource=resource.position)
            QuotientOp(
                parameter_operand(
                    binding_refs.substrate_preference, context, axis_positions
                ),
                parameter_operand(binding_refs.half_saturation, context, axis_positions),
            )
        end for resource in resources
    )
    total_substrate_availability = ProductPowerSumOp{1}(
        resource_operands, substrate_affinities
    )
    return (total_substrate_availability,)
end

_consumption_rate_appender(::GrazingFormulation) = _living_consumption_rates!
_consumption_rate_appender(::HeterotrophicConsumption) = _heterotrophic_consumption_rates!

function process_rate_specs(
    named::CanonicalProcess{Process}, context::CompileContext
) where {Process<:Consumption}
    layout = context.layout
    formulation = named.process.formulation
    consumers = _realize_participants(named.semantic_facts.consumer_states, layout)
    # Filtering a vector keeps each consumer's prey count out of the type of its diet.
    resources = collect(_realize_participants(named.semantic_facts.resources, layout))
    binding_refs = named.binding_refs.process
    append_rates! = _consumption_rate_appender(formulation)
    rates = RateSpec[]

    if named.process.fixed_links
        binding = context.definition.parameter_bindings[binding_refs.palatability]
        lookup = _parameter_lookup(context.plan, binding.parameter)
        diet = getproperty(context.parameters, binding.parameter)
        prior = getproperty(context.prior_parameters, binding.parameter)
        omitted = Set{Tuple{Int,Int}}()
    end
    for consumer in consumers
        eligible = if named.process.fixed_links
            filter(resources) do resource
                indices = lookup(consumer.position.entity, resource.position.entity).indices
                absent = iszero(diet[indices...])
                if prior !== diet && absent != iszero(prior[indices...])
                    throw(ArgumentError("fixed grazing links cannot depend on pruned drivers"))
                end
                absent || return true
                push!(omitted, indices)
                return false
            end
        else
            resources
        end
        isempty(eligible) && continue
        shared_operands = _shared_consumption_operands(
            formulation, consumer, eligible, binding_refs, context
        )
        for resource in eligible
            axis_positions = (consumer=consumer.position, resource=resource.position)
            append_rates!(
                rates,
                named,
                context,
                consumer,
                resource,
                binding_refs,
                axis_positions,
                shared_operands,
            )
        end
    end

    if named.process.fixed_links && !isempty(omitted)
        push!(
            context.excluded_links,
            ExcludedLinks(process_id(named), binding.parameter, omitted),
        )
    end
    return Tuple(rates)
end
