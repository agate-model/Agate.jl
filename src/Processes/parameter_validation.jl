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

"""Validate coupled formulation constraints against any runtime-compatible parameter container."""
function validate_parameter_constraints(parameters, constraints::Tuple)
    for constraint in constraints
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
            minimum = ParameterValueRef(
                minimum_binding.parameter,
                (parameter_storage_index(plan, minimum_binding.parameter, 1, entity),),
            )
            maximum = ParameterValueRef(
                maximum_binding.parameter,
                (parameter_storage_index(plan, maximum_binding.parameter, 1, entity),),
            )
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

"""Require each implicitly composed consumer to match every living prey entity.

These constraints use the same realized parameter storage as compiled fluxes, including
size classes, user overrides and active-parameter updates.
"""
function _append_matching_composition_constraints!(
    constraints, definition, layout, plan, named
)
    process = named.process
    process isa Consumption && process.formulation isa GrazingFormulation || return nothing

    for consumer in process.consumers
        consumer_composition = composition(getproperty(definition.components, consumer))
        for element in keys(consumer_composition), prey in process.resources
            prey_composition = composition(getproperty(definition.components, prey))
            hasproperty(prey_composition, element) || throw(
                ArgumentError(
                    "process :$(process_id(named)) prey :$prey must have implicit " *
                    ":$element composition to match consumer :$consumer",
                ),
            )
            prey_parameter = getproperty(prey_composition, element)
            consumer_parameter = getproperty(consumer_composition, element)
            for consumer_entity in component_entities(layout, consumer)
                consumer_ref = ParameterValueRef(
                    consumer_parameter,
                    (
                        parameter_storage_index(
                            plan, consumer_parameter, 1, consumer_entity
                        ),
                    ),
                )
                for prey_entity in component_entities(layout, prey)
                    prey_ref = ParameterValueRef(
                        prey_parameter,
                        (parameter_storage_index(plan, prey_parameter, 1, prey_entity),),
                    )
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
        for group_refs in (all(ref -> ref isa Int, values(refs)) ? (refs,) : values(refs))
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
