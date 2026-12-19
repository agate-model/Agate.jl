"""One model parameter after layout-dependent realization."""
struct PlannedParameter{
    Definition,Axes,StorageShape,StorageLabels,StorageDiameters,Applicability
}
    name::Symbol
    definition::Definition
    naxes::Int
    axes::Axes
    storage_shape::StorageShape
    storage_labels::StorageLabels
    storage_diameters::StorageDiameters
    applicability::Applicability
    runtime_bound::Bool
end

"""Single host-side realization of parameter storage and runtime eligibility."""
struct ParameterPlan{Parameters}
    parameters::Parameters
end

function _parameter_axis_entities(bindings::Tuple, binding_entities::Tuple, name::Symbol)
    return Tuple(
        entities for
        (binding, entities) in zip(bindings, binding_entities) if binding.parameter === name
    )
end

function _layout_axis_entities(layout::ModelLayout, components::Tuple)
    entities = Symbol[]
    for component in components
        hasproperty(layout.component_entities, component) || throw(
            ArgumentError(
                "parameter applicability references unrealized component :$component"
            ),
        )
        append!(entities, component_entities(layout, component))
    end
    return Tuple(entities)
end

function _resolved_binding_axis_entities(
    definition::CanonicalModelDefinition, layout::ModelLayout
)
    return map(definition.parameter_bindings) do binding
        return map(
            components -> _layout_axis_entities(layout, components), binding.axis_components
        )
    end
end

function _layout_storage_order(layout::ModelLayout)
    labels = Symbol[layout.size_classes...]
    seen = Set(labels)
    for entities in values(layout.component_entities), entity in entities
        entity in seen && continue
        push!(labels, entity)
        push!(seen, entity)
    end
    return Tuple(labels)
end

function _union_storage_labels(
    layout::ModelLayout, name::Symbol, naxes::Int, axis_entities::Tuple
)
    naxes == 0 && return ()
    isempty(axis_entities) && throw(
        ArgumentError(
            "parameter :$name has requirement-derived storage but no resolved process applicability",
        ),
    )
    order = _layout_storage_order(layout)
    return ntuple(naxes) do dimension
        flat = Set(entity for entities in axis_entities for entity in entities[dimension])
        labels = Tuple(label for label in order if label in flat)
        length(labels) == length(flat) || throw(
            ArgumentError(
                "parameter :$name applicability contains entities outside the realized layout",
            ),
        )
        return labels
    end
end

function _planned_parameter_axes(definition, name, parameter::ConstructionParameter)
    return isnothing(parameter.axes) ? () : (parameter.axes,)
end
function _planned_parameter_axes(definition, name, parameter::Parameter)
    index = findfirst(binding -> binding.parameter === name, definition.parameter_bindings)
    isnothing(index) && throw(
        ArgumentError(
            "Parameter :$name has no scientific requirement binding after canonicalization",
        ),
    )
    return definition.parameter_bindings[index].axes
end

# A role-indexed construction input uses the axes of the parameters it derives.
# The binding metadata is available before any parameter values are materialized.
function _construction_axis_entities(definition, binding_entities, name, axis)
    entities = Tuple[]
    for (binding, labels) in zip(definition.parameter_bindings, binding_entities)
        default = getproperty(definition.parameter_definitions, binding.parameter).default
        default isa DerivedDefault && name in default.deps || continue
        dimension = findfirst(==(axis), binding.axes)
        isnothing(dimension) || push!(entities, (labels[dimension],))
    end
    isempty(entities) && throw(
        ArgumentError(
            "construction parameter :$name has no dependent parameter with axis :$axis"
        ),
    )
    return Tuple(entities)
end

function _parameter_storage_labels(layout, name, axes, axis_entities)
    naxes = length(axes)
    naxes == 0 && return ()
    if isempty(axis_entities)
        axes == (:plankton,) || throw(
            ArgumentError(
                "construction-only parameter :$name has unsupported explicit axes $axes"
            ),
        )
        return (layout.size_classes,)
    end
    return _union_storage_labels(layout, name, naxes, axis_entities)
end

function _parameter_applicability(naxes::Int, axis_entities::Tuple)
    naxes == 2 || return ()
    edges = Tuple{Symbol,Symbol}[]
    seen = Set{eltype(edges)}()
    for (rows, columns) in axis_entities, row in rows, column in columns
        edge = (row, column)
        in!(edge, seen) || push!(edges, edge)
    end
    return Tuple(edges)
end

function _diameter_by_entity(layout::ModelLayout)
    values = Dict{Symbol,Any}(
        entity => diameter for
        (entity, diameter) in zip(layout.size_classes, layout.size_class_diameters)
    )
    for component in keys(layout.component_entities)
        diameters = getproperty(layout.component_diameters, component)
        isnothing(diameters) && continue
        for (entity, diameter) in
            zip(getproperty(layout.component_entities, component), diameters)
            values[entity] = diameter
        end
    end
    return values
end

function _storage_diameters(naxes, labels, diameter_by_entity)
    naxes == 1 || return nothing
    axis = only(labels)
    all(label -> haskey(diameter_by_entity, label), axis) || return nothing
    return Tuple(diameter_by_entity[label] for label in axis)
end

function _planned_parameter(
    definition, layout, name, parameter, binding_entities, diameters
)
    axis_entities = _parameter_axis_entities(
        definition.parameter_bindings, binding_entities, name
    )
    axes = _planned_parameter_axes(definition, name, parameter)
    if parameter isa ConstructionParameter && !isempty(axes) && axes != (:plankton,)
        axis_entities = _construction_axis_entities(
            definition, binding_entities, name, only(axes)
        )
    end
    naxes = length(axes)
    labels = _parameter_storage_labels(layout, name, axes, axis_entities)
    return PlannedParameter(
        name,
        parameter,
        naxes,
        axes,
        map(length, labels),
        labels,
        _storage_diameters(naxes, labels, diameters),
        _parameter_applicability(naxes, axis_entities),
        parameter isa Parameter,
    )
end

"""Build the authoritative realized parameter plan after `ModelLayout` exists."""
function build_parameter_plan(definition::CanonicalModelDefinition, layout::ModelLayout)
    definitions =
        isnothing(definition.parameter_definitions) ? (;) : definition.parameter_definitions
    binding_entities = _resolved_binding_axis_entities(definition, layout)
    diameters = _diameter_by_entity(layout)
    names = keys(definitions)
    parameters = NamedTuple{names}(
        ntuple(length(names)) do i
            name = names[i]
            return _planned_parameter(
                definition,
                layout,
                name,
                getproperty(definitions, name),
                binding_entities,
                diameters,
            )
        end,
    )
    return ParameterPlan(parameters)
end

function planned_parameter(plan::ParameterPlan, name::Symbol)
    return if hasproperty(plan.parameters, name)
        getproperty(plan.parameters, name)
    else
        throw(ArgumentError("unknown parameter :$name"))
    end
end

"""Resolve one realized entity directly to its realized parameter-storage index."""
function parameter_storage_index(
    plan::ParameterPlan, name::Symbol, dimension::Int, entity::Symbol
)
    parameter = planned_parameter(plan, name)
    1 <= dimension <= parameter.naxes || throw(
        ArgumentError("parameter :$name has no realized storage dimension $dimension")
    )
    labels = parameter.storage_labels[dimension]
    index = findfirst(==(entity), labels)
    isnothing(index) && throw(
        ArgumentError(
            "parameter :$name realized entity :$entity is not present on realized storage dimension $dimension",
        ),
    )
    return index
end

"""Resolve a binding's labelled participants in its declared axis order."""
function parameter_storage_indices(
    plan::ParameterPlan, binding::ParameterBinding, axis_positions::NamedTuple
)
    return ntuple(length(binding.axes)) do dimension
        axis = binding.axes[dimension]
        hasproperty(axis_positions, axis) || throw(
            ArgumentError(
                "parameter :$(binding.parameter) axis :$axis has no realized runtime position",
            ),
        )
        position = getproperty(axis_positions, axis)
        return parameter_storage_index(plan, binding.parameter, dimension, position.entity)
    end
end

function _runtime_parameter_names(plan::ParameterPlan)
    return Tuple(
        name for (name, parameter) in pairs(plan.parameters) if parameter.runtime_bound
    )
end

"""Return the fully realized values that compiled equations read."""
function runtime_parameter_values(plan::ParameterPlan, values::NamedTuple)
    names = _runtime_parameter_names(plan)
    return NamedTuple{names}(Tuple(getproperty(values, name) for name in names))
end

"""Compact host metadata used by introspection and active-parameter selection."""
function parameter_plan_metadata(definition::CanonicalModelDefinition, plan::ParameterPlan)
    names = keys(plan.parameters)
    runtime_parameter_names = _runtime_parameter_names(plan)
    return NamedTuple{names}(
        ntuple(length(names)) do i
            parameter = getproperty(plan.parameters, names[i])
            derived_runtime_parameters = Tuple(
                target for target in runtime_parameter_names if begin
                    default = getproperty(plan.parameters, target).definition.default
                    default isa DerivedDefault && names[i] in default.deps
                end
            )
            domains = Tuple(
                unique([
                    binding.domain for binding in definition.parameter_bindings if
                    binding.parameter === names[i]
                ]),
            )
            return (;
                naxes=parameter.naxes,
                axes=parameter.axes,
                shape=parameter.storage_shape,
                labels=parameter.storage_labels,
                applicability=parameter.applicability,
                domains,
                runtime_bound=parameter.runtime_bound,
                derived_runtime_parameters,
            )
        end,
    )
end
