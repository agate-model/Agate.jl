using ..Components: ModelLayout

using ..Library.Allometry: _palatability_matrix, allometric_palatability_unimodal

"""Check that a trait vector preserves the construction precision during evaluation."""
@inline function _require_scalar_vector(
    ::Type{T}, v::AbstractVector, name::Symbol
) where {T<:Number}
    eltype(v) === _parameter_scalar_type(T, eltype(v)) && return v
    throw(
        ArgumentError(
            "expected trait vector :$name to have eltype $(T); got eltype $(eltype(v)) (type: $(typeof(v))). " *
            "Traits must use the construction scalar type. No implicit casting is performed.",
        ),
    )
end

"""Derive consumer-by-prey palatability from size traits, with optional prey protection.

The keywords `ratio`, `specificity` and `protection` bind the scientific roles to the
model's parameter names. Use `axes=:consumer` for predator traits and `axes=:resource`
for prey protection in their `ConstructionParameter` definitions.
"""
struct AllometricPalatability{Ratio,Specificity,Protection} end

function AllometricPalatability(;
    ratio::Symbol=:optimum_predator_prey_ratio,
    specificity::Symbol=:specificity,
    protection::Symbol=:protection,
)
    return AllometricPalatability{ratio,specificity,protection}()
end

"""Broadcast one consumer-indexed value across every resource for that consumer.

The single declared dependency must be a vector containing the realized consumers.
Use `ConstructionParameter(...; axes=:consumer)` for a consumer-indexed input.
The result is a consumer-by-resource matrix whose rows repeat the corresponding consumer value.
"""
struct BroadcastConsumerAcrossResources end

# Resolve the output entities against each dependency's own storage during setup.
function _entity_indices(labels, entities, output, input=nothing)
    return map(entities) do entity
        index = findfirst(==(entity), labels)
        if isnothing(index)
            source = isnothing(input) ? "layout" : "input :$input"
            throw(
                ArgumentError(
                    "derived default :$output $source does not contain entity :$entity"
                ),
            )
        end
        return index
    end
end

function _dependency_indices(parameter, dependency, entities)
    labels = only(getproperty(parameter.dependency_labels, dependency))
    return collect(_entity_indices(labels, entities, parameter.name, dependency))
end

function _prepare_palatability(
    ::AllometricPalatability{Ratio,Specificity,Protection},
    consumer_diameters,
    prey_diameters,
    ratio_indices,
    specificity_indices,
    protection_indices,
) where {Ratio,Specificity,Protection}
    return function (params)
        T = eltype(consumer_diameters)
        ratios = _require_scalar_vector(T, getproperty(params, Ratio), Ratio)
        specificity = _require_scalar_vector(
            T, getproperty(params, Specificity), Specificity
        )
        protection = if isnothing(protection_indices)
            zero(prey_diameters)
        else
            values = _require_scalar_vector(T, getproperty(params, Protection), Protection)
            values[protection_indices]
        end
        # Any of the three traits can carry derivatives, even with a fixed ratio.
        ratios, specificity, protection = promote(ratios, specificity, protection)
        return _palatability_matrix(
            consumer_diameters,
            prey_diameters,
            ratios[ratio_indices],
            specificity[specificity_indices],
            protection,
            allometric_palatability_unimodal,
        )
    end
end

function prepare_default(
    deriver::AllometricPalatability{Ratio,Specificity,Protection},
    ::Any,
    layout::ModelLayout{T},
    parameter,
) where {Ratio,Specificity,Protection,T}
    consumers, prey = parameter.storage_labels
    if isempty(consumers) || isempty(prey)
        shape = parameter.storage_shape
        return params ->
            Matrix{promote_type(T, map(eltype, values(params))...)}(undef, shape)
    end
    function entity_diameters(labels)
        indices = _entity_indices(layout.size_classes, labels, parameter.name)
        diameters = Vector{T}(undef, length(indices))
        for (j, i) in enumerate(indices)
            diameter = layout.size_class_diameters[i]
            isnothing(diameter) && throw(
                ArgumentError(
                    "derived default :$(parameter.name) requires a diameter for :$(layout.size_classes[i])",
                ),
            )
            diameters[j] = diameter
        end
        return diameters
    end
    protection_indices = if hasproperty(parameter.dependency_labels, Protection)
        _dependency_indices(parameter, Protection, prey)
    else
        nothing
    end
    return _prepare_palatability(
        deriver,
        entity_diameters(consumers),
        entity_diameters(prey),
        _dependency_indices(parameter, Ratio, consumers),
        _dependency_indices(parameter, Specificity, consumers),
        protection_indices,
    )
end

function _prepare_consumer_broadcast(
    ::Type{T}, consumer_indices, nresources
) where {T<:Real}
    return function (params)
        trait = first(values(params))
        S = _parameter_scalar_type(T, eltype(trait))
        output = similar(trait, S, length(consumer_indices), nresources)
        _require_scalar_vector(eltype(output), trait, first(keys(params)))
        output .= trait[consumer_indices]
        return output
    end
end

function prepare_default(
    ::BroadcastConsumerAcrossResources, ::Any, layout::ModelLayout, parameter
)
    consumers, resources = parameter.storage_labels
    dependency = only(keys(parameter.dependency_labels))
    indices = _dependency_indices(parameter, dependency, consumers)
    return _prepare_consumer_broadcast(layout.scalar_type, indices, length(resources))
end

"""
    InteractionMatrix(rule)

Derive a consumer-by-resource parameter from a scalar `rule(consumer, resource, shared)`.
The rule runs on the host for every storage cell, including pairs unused by the processes.
Each entity has a `name`, a `pft`, a `diameter` and a `traits` named tuple. Pools have
`nothing` for both `pft` and `diameter`. Unsized populations have `nothing` for `diameter`.
Declare the inputs in `DerivedDefault` with axes `:consumer`
or `:resource` for local traits and no axes for scalars in `shared`.

```julia
using Agate.Parameters: ConstructionParameter, DerivedDefault, InteractionMatrix, Parameter

efficiency(consumer, resource, shared) =
    consumer.traits.maximum_efficiency * resource.traits.food_quality

maximum_efficiency = ConstructionParameter([0.8, 0.5]; axes=:consumer)
food_quality = ConstructionParameter([0.25, 0.5, 1.0]; axes=:resource)
assimilation = Parameter(
    DerivedDefault(InteractionMatrix(efficiency); deps=(:maximum_efficiency, :food_quality))
)
```
"""
struct InteractionMatrix{Rule}
    rule::Rule
end

# Keep axes with both plankton and pools concrete, including during trait updates.
struct InteractionEntity{Diameter,Traits}
    name::Symbol
    pft::Union{Nothing,Symbol}
    diameter::Union{Nothing,Diameter}
    traits::Traits
end

function _interaction_axis(
    parameter, role, labels, classes::Dict{Symbol,Entity}
) where {Entity}
    names = Tuple(
        name for (name, axes) in pairs(parameter.dependency_axes) if axes == (role,)
    )
    indices = NamedTuple{names}(
        map(name -> _dependency_indices(parameter, name, labels), names)
    )
    entities = Entity[
        get(classes, name, Entity(name, nothing, nothing, nothing)) for name in labels
    ]
    return (; entities, indices)
end

@inline function _interaction_entity(::Type{T}, axis, params, i) where {T}
    inputs = NamedTuple{keys(axis.indices)}(params)
    traits = map((input, indices) -> input[indices[i]], inputs, axis.indices)
    entity = axis.entities[i]
    return InteractionEntity{T,typeof(traits)}(
        entity.name, entity.pft, entity.diameter, traits
    )
end

function _prepare_interaction(
    ::Type{T}, rule, consumers, resources, ::Val{Shared}
) where {T,Shared}
    return function (params)
        shared = NamedTuple{Shared}(params)
        S = promote_type(T, map(eltype, values(params))...)
        output = Matrix{S}(undef, length(consumers.entities), length(resources.entities))
        for j in axes(output, 2)
            resource = _interaction_entity(T, resources, params, j)
            for i in axes(output, 1)
                consumer = _interaction_entity(T, consumers, params, i)
                output[i, j] = rule(consumer, resource, shared)
            end
        end
        return output
    end
end

function prepare_default(
    provider::InteractionMatrix, ::Any, layout::ModelLayout{T}, parameter
) where {T}
    parameter.axes == (:consumer, :resource) || throw(
        ArgumentError(
            "InteractionMatrix :$(parameter.name) requires (:consumer, :resource) axes"
        ),
    )
    for (name, axes) in pairs(parameter.dependency_axes)
        axes in ((), (:consumer,), (:resource,)) || throw(
            ArgumentError(
                "InteractionMatrix :$(parameter.name) input :$name has unsupported axes $axes",
            ),
        )
    end
    shared = Tuple(
        name for (name, axes) in pairs(parameter.dependency_axes) if isempty(axes)
    )
    Entity = InteractionEntity{T,Nothing}
    classes = Dict{Symbol,Entity}()
    for (pft, indices) in pairs(layout.pft_indices), i in indices
        name = layout.size_classes[i]
        classes[name] = Entity(name, pft, layout.size_class_diameters[i], nothing)
    end
    rows, columns = parameter.storage_labels
    consumers = _interaction_axis(parameter, :consumer, rows, classes)
    resources = _interaction_axis(parameter, :resource, columns, classes)
    return _prepare_interaction(T, provider.rule, consumers, resources, Val(shared))
end
