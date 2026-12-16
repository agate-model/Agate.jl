using ..Components: ModelLayout

using ..Library.Allometry: _palatability_matrix, allometric_palatability_unimodal_protection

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
function _entity_indices(labels, entities, name)
    return map(entities) do entity
        index = findfirst(==(entity), labels)
        isnothing(index) && throw(
            ArgumentError("derived default input :$name does not contain entity :$entity"),
        )
        return index
    end
end

function _dependency_indices(parameter, dependency, entities)
    labels = only(getproperty(parameter.dependency_labels, dependency))
    return collect(_entity_indices(labels, entities, dependency))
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
            allometric_palatability_unimodal_protection,
        )
    end
end

function prepare_default(
    deriver::AllometricPalatability{Ratio,Specificity,Protection},
    ::Any,
    layout::ModelLayout,
    parameter,
) where {Ratio,Specificity,Protection}
    consumers, prey = parameter.storage_labels
    diameters(labels) = layout.scalar_type[
        layout.size_class_diameters[i] for
        i in _entity_indices(layout.size_classes, labels, parameter.name)
    ]
    protection_indices = if hasproperty(parameter.dependency_labels, Protection)
        _dependency_indices(parameter, Protection, prey)
    else
        nothing
    end
    return _prepare_palatability(
        deriver,
        diameters(consumers),
        diameters(prey),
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
