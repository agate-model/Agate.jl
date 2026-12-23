@inline function parameter_domain_valid(value, domain::Symbol)
    domain === :any && return true
    value isa Real && !(value isa Bool) && isfinite(value) || return false
    domain === :finite && return true
    domain === :nonnegative && return value >= zero(value)
    domain === :positive && return value > zero(value)
    domain === :unit_interval && return zero(value) <= value <= one(value)
    return false
end

_parameter_entries(value::Number) = (value,)
_parameter_entries(value) = value

function _validate_parameter_domains(bindings::Tuple, parameter_values::NamedTuple)
    for binding in bindings
        value = getproperty(parameter_values, binding.parameter)
        for entry in _parameter_entries(value)
            parameter_domain_valid(entry, binding.domain) && continue
            throw(
                ArgumentError(
                    "process :$(binding.process) path $(binding.path) requirement :$(binding.requirement_name) " *
                    "parameter :$(binding.parameter) must satisfy domain :$(binding.domain); got $entry",
                ),
            )
        end
    end
    return nothing
end

"""One fully realized runtime parameter entry used by a coupled scientific constraint."""
struct ParameterValueRef{Parameter,Indices}
    indices::Indices
end

function ParameterValueRef(parameter::Symbol, indices)
    return ParameterValueRef{parameter,typeof(indices)}(indices)
end

function ParameterValueRef(plan::ParameterPlan, parameter::Symbol, entity::Symbol)
    index = parameter_storage_index(plan, parameter, 1, entity)
    return ParameterValueRef(parameter, (index,))
end

_parameter_name(::ParameterValueRef{Parameter}) where {Parameter} = Parameter

struct OrderedParameterConstraint{Lower,Upper,Path}
    lower::Lower
    upper::Upper
    process::Symbol
    path::Path
    entity::Symbol
end

struct ProductFractionConstraint{Terms}
    terms::Terms
    process::Symbol
    entity::Union{Nothing,Symbol}
end

"""One prey-consumer elemental-ratio equality on realized plankton entities."""
struct MatchingCompositionConstraint{Prey,Consumer}
    prey::Prey
    consumer::Consumer
    process::Symbol
    prey_entity::Symbol
    consumer_entity::Symbol
    element::Symbol
end

"""Fixed-composition balance for one element across the size classes of a component pair."""
struct AssimilationConstraint{Links}
    process::Symbol
    element::Symbol
    links::Links
end

@inline function _parameter_value(
    parameters, reference::ParameterValueRef{Parameter}
) where {Parameter}
    value = getproperty(parameters, Parameter)
    isempty(reference.indices) && return value
    return value[reference.indices...]
end

function _validate_parameter_constraint(parameters, constraint::OrderedParameterConstraint)
    minimum = _parameter_value(parameters, constraint.lower)
    maximum = _parameter_value(parameters, constraint.upper)
    maximum > minimum && return nothing
    return throw(
        ArgumentError(
            "process :$(constraint.process) path $(constraint.path) entity :$(constraint.entity) " *
            "parameter :$(_parameter_name(constraint.upper)) must be greater than " *
            ":$(_parameter_name(constraint.lower))=$minimum; got $maximum",
        ),
    )
end

function _validate_parameter_constraint(parameters, constraint::ProductFractionConstraint)
    fractions = map(reference -> _parameter_value(parameters, reference), constraint.terms)
    total = sum(fractions)
    zero(total) <= total <= one(total) && return nothing
    entity = isnothing(constraint.entity) ? "" : " entity :$(constraint.entity)"
    return throw(
        ArgumentError(
            "product fractions for process :$(constraint.process)$entity sum to $total; expected a value " *
            "in [0, 1] so the omitted product receives a conservative remainder",
        ),
    )
end

function _validate_parameter_constraint(
    parameters, constraint::MatchingCompositionConstraint
)
    prey_ratio = _parameter_value(parameters, constraint.prey)
    consumer_ratio = _parameter_value(parameters, constraint.consumer)
    prey_ratio == consumer_ratio && return nothing
    return throw(
        ArgumentError(
            "process :$(constraint.process) implicit :$(constraint.element) composition must " *
            "match between prey :$(constraint.prey_entity) ($prey_ratio) and " *
            "consumer :$(constraint.consumer_entity) ($consumer_ratio)",
        ),
    )
end

function _validate_parameter_constraint(parameters, constraint::AssimilationConstraint)
    for link in constraint.links
        refs = link.refs
        iszero(_parameter_value(parameters, refs.palatability)) && continue
        required =
            _parameter_value(parameters, refs.assimilation) *
            _parameter_value(parameters, refs.consumer)
        available = if hasproperty(refs, :prey)
            _parameter_value(parameters, refs.prey)
        else
            zero(required)
        end
        available >= required || throw(
            ArgumentError(
                "process :$(constraint.process) prey :$(link.prey) supplies $available " *
                "of :$(constraint.element) per unit consumed, but consumer :$(link.consumer) requires $required",
            ),
        )
    end
    return nothing
end

function _constraint_references(c::AssimilationConstraint)
    return Iterators.flatten(link.refs for link in c.links)
end
_constraint_references(c::OrderedParameterConstraint) = (c.lower, c.upper)
_constraint_references(c::ProductFractionConstraint) = c.terms
_constraint_references(c::MatchingCompositionConstraint) = (c.prey, c.consumer)

# A change to either side requires checking the complete constraint.
function constraint_is_active(constraint, selection)
    return any(_constraint_references(constraint)) do reference
        slots = get(selection, _parameter_name(reference), ())
        return slots isa Integer || any(slot -> slot.indices == reference.indices, slots)
    end
end

"""Validate coupled formulation constraints against any runtime-compatible parameter container."""
function validate_parameter_constraints(parameters, constraints::Tuple, selection=nothing)
    for constraint in constraints
        isnothing(selection) || constraint_is_active(constraint, selection) || continue
        _validate_parameter_constraint(parameters, constraint)
    end
    return nothing
end

function _append_ordered_constraints!(
    constraints, definition, layout, plan, named, path, refs, formulation
)
    rules = parameter_order_constraints(formulation)
    isempty(rules) && return nothing
    resolved_bindings = _bindings_from_refs(definition, refs)
    for (lower, upper) in rules
        minimum_binding = getproperty(resolved_bindings, lower)
        maximum_binding = getproperty(resolved_bindings, upper)
        minimum_entities = _layout_axis_entities(
            layout, only(minimum_binding.axis_components)
        )
        maximum_entities = _layout_axis_entities(
            layout, only(maximum_binding.axis_components)
        )
        minimum_entities == maximum_entities || throw(
            ArgumentError(
                "ordered parameter requirements :$lower and :$upper for process :$(process_id(named)) path $path resolve to different entities",
            ),
        )
        for entity in minimum_entities
            minimum = ParameterValueRef(plan, minimum_binding.parameter, entity)
            maximum = ParameterValueRef(plan, maximum_binding.parameter, entity)
            push!(
                constraints,
                OrderedParameterConstraint(
                    minimum, maximum, process_id(named), path, entity
                ),
            )
        end
    end
    return nothing
end

function _append_factor_constraints!(
    constraints, definition, layout, plan, named, path, factor, refs
)
    _append_ordered_constraints!(
        constraints,
        definition,
        layout,
        plan,
        named,
        path,
        refs.parameters,
        formulation(factor),
    )
    for (name, subfactor) in pairs(factor_subfactors(factor))
        _append_factor_constraints!(
            constraints,
            definition,
            layout,
            plan,
            named,
            factor_subfactor_path(path, factor, name),
            subfactor,
            getproperty(refs.subfactors, name),
        )
    end
    return nothing
end

function _append_product_constraints!(constraints, definition, layout, plan, named)
    products = process_products(named.process)
    # A single explicit fraction already has the :unit_interval domain.
    (isnothing(products) || length(products.fractions) < 2) && return nothing
    bindings = map(values(named.binding_refs.products.fractions)) do refs
        return definition.parameter_bindings[refs.fraction]
    end
    entities = if isempty(products.fraction_axes)
        (nothing,)
    else
        _layout_axis_entities(layout, participants(named).plankton)
    end
    for entity in entities
        positions = (plankton=(; entity),)
        terms = map(bindings) do binding
            indices = parameter_storage_indices(plan, binding, positions)
            return ParameterValueRef(binding.parameter, indices)
        end
        push!(constraints, ProductFractionConstraint(terms, process_id(named), entity))
    end
    return nothing
end

# Resolve storage labels once per axis before iterating over feeding links.
function _parameter_lookup(::Val{Name}, labels) where {Name}
    indices = map(axis -> Dict{Symbol,Int}(zip(axis, eachindex(axis))), labels)
    return (entities...) -> ParameterValueRef(Name, map(getindex, indices, entities))
end

"""Palatability entries omitted from one grazing process after realization."""
struct ExcludedLinks
    process::Symbol
    parameter::Symbol
    indices::Set{Tuple{Int,Int}}
end

function constraint_is_active(links::ExcludedLinks, selection)
    return any(slot -> slot.indices in links.indices, get(selection, links.parameter, ()))
end

function _validate_parameter_constraint(parameters, links::ExcludedLinks)
    matrix = getproperty(parameters, links.parameter)
    for indices in links.indices
        iszero(matrix[indices...]) || throw(
            ArgumentError(
                "reconstruct the model to add a grazing link to :$(links.process)"
            ),
        )
    end
    return nothing
end

# Lowering uses entity labels, while validation checks the same links in parameter storage.
function fixed_grazing_links(definition, layout, plan, parameters)
    excluded = Dict{Symbol,Set{Tuple{Symbol,Symbol}}}()
    constraints = ExcludedLinks[]
    for named in values(definition.processes)
        process = named.process
        process isa Consumption && process.fixed_links || continue
        binding = definition.parameter_bindings[named.binding_refs.process.palatability]
        name = binding.parameter
        lookup = _parameter_lookup(Val(name), planned_parameter(plan, name).storage_labels)
        labels = Set{Tuple{Symbol,Symbol}}()
        indices = Set{Tuple{Int,Int}}()
        consumers, resources = map(
            group -> _layout_axis_entities(layout, group), binding.axis_components
        )
        for consumer in consumers, resource in resources
            ref = lookup(consumer, resource)
            iszero(_parameter_value(parameters, ref)) || continue
            push!(labels, (consumer, resource))
            push!(indices, ref.indices)
        end
        excluded[process_id(named)] = labels
        isempty(indices) ||
            push!(constraints, ExcludedLinks(process_id(named), name, indices))
    end
    return excluded, Tuple(constraints)
end

# Group links in an array so the constraint tuple does not grow with the number of size pairs.
function _assimilation_constraint(
    process,
    element,
    palatability,
    assimilation,
    consumers,
    prey,
    consumer_ratio,
    prey_ratio,
)
    links = map(Iterators.product(consumers, prey)) do (consumer, resource)
        refs = (
            consumer=consumer_ratio(consumer),
            palatability=palatability(consumer, resource),
            assimilation=assimilation(consumer, resource),
        )
        if !isnothing(prey_ratio)
            refs = (; refs..., prey=prey_ratio(resource))
        end
        return (; consumer, prey=resource, refs)
    end
    return AssimilationConstraint(process, element, links)
end

"""Require each implicitly composed consumer to match or be supplied by each prey.

These constraints use the same realized parameter storage as compiled fluxes, including
size classes, user overrides and active-parameter updates.
"""
function _append_matching_composition_constraints!(
    constraints, definition, layout, plan, named
)
    process = named.process
    process isa Consumption && process.formulation isa GrazingFormulation || return nothing

    if process.assimilation_basis === :consumer
        lookups = Dict{Symbol,Any}()
        lookup(name) = get!(lookups, name) do
            labels = planned_parameter(plan, name).storage_labels
            return _parameter_lookup(Val(name), labels)
        end
        bindings = _bindings_from_refs(definition, named.binding_refs.process)
        palatability = lookup(bindings.palatability.parameter)
        assimilation = lookup(bindings.assimilation.parameter)
    end
    for consumer in process.consumers
        consumer_composition = composition(getproperty(definition.components, consumer))
        for element in keys(consumer_composition), prey in process.resources
            prey_composition = composition(getproperty(definition.components, prey))
            consumer_parameter = getproperty(consumer_composition, element)
            prey_entities = component_entities(layout, prey)
            consumer_entities = component_entities(layout, consumer)
            if process.assimilation_basis === :consumer
                prey_parameter = get(prey_composition, element, nothing)
                constraint = _assimilation_constraint(
                    process_id(named),
                    element,
                    palatability,
                    assimilation,
                    collect(consumer_entities),
                    collect(prey_entities),
                    lookup(consumer_parameter),
                    isnothing(prey_parameter) ? nothing : lookup(prey_parameter),
                )
                push!(constraints, constraint)
                continue
            end
            hasproperty(prey_composition, element) || throw(
                ArgumentError(
                    "process :$(process_id(named)) prey :$prey must have implicit " *
                    ":$element composition to match consumer :$consumer",
                ),
            )
            prey_parameter = getproperty(prey_composition, element)
            for (i, consumer_entity) in enumerate(consumer_entities)
                consumer_ref = ParameterValueRef(plan, consumer_parameter, consumer_entity)
                # Exact equality with the first consumer ties all prey ratios together.
                nprey = i == 1 ? length(prey_entities) : 1
                for prey_entity in Iterators.take(prey_entities, nprey)
                    prey_ref = ParameterValueRef(plan, prey_parameter, prey_entity)
                    push!(
                        constraints,
                        MatchingCompositionConstraint(
                            prey_ref,
                            consumer_ref,
                            process_id(named),
                            prey_entity,
                            consumer_entity,
                            element,
                        ),
                    )
                end
            end
        end
    end
    return nothing
end

"""Build layout-resolved coupled scientific constraints once during model setup."""
function parameter_constraints(
    definition::CanonicalModelDefinition, layout::ModelLayout, plan::ParameterPlan
)
    constraints = Any[]
    for named in values(definition.processes)
        for (name, factor) in pairs(factors(named))
            _append_factor_constraints!(
                constraints,
                definition,
                layout,
                plan,
                named,
                (:factors, name),
                factor,
                getproperty(named.binding_refs.factors, name),
            )
        end
        refs = named.binding_refs.process
        groups = isnothing(_binding_role(named.process)) ? (refs,) : values(refs)
        for group_refs in groups
            _append_ordered_constraints!(
                constraints,
                definition,
                layout,
                plan,
                named,
                (),
                group_refs,
                formulation(named),
            )
        end
        _append_product_constraints!(constraints, definition, layout, plan, named)
        _append_matching_composition_constraints!(
            constraints, definition, layout, plan, named
        )
    end
    return Tuple(constraints)
end

"""Validate formulation-owned scientific domains and coupled constraints on realized values."""
function validate_realized_parameters(
    bindings::Tuple, parameter_values::NamedTuple, constraints::Tuple
)
    _validate_parameter_domains(bindings, parameter_values)
    validate_parameter_constraints(parameter_values, constraints)
    return nothing
end
