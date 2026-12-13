export AbstractDefaultProvider
export Parameter
export ConstructionParameter
export parameter_definitions
export DerivedDefault
export NoDefault
export DiameterIndexedVectorDefault
export derive_default
export prepare_default

"""Abstract supertype for construction-time default providers.

Default providers produce concrete numeric values (scalars, vectors, matrices)
on the host during construction. Derived defaults also support subsequent CPU
trait evaluations; constructed parameter storage can be moved to a GPU via `Adapt`.
"""
abstract type AbstractDefaultProvider end

"""A literal parameter default.

Scalar parameters use the literal value after conversion to the construction scalar
type. For vector and matrix parameters, scalar defaults fill the resolved storage shape;
array defaults are copied and converted to the construction scalar type.
"""
struct ConstantDefault{Value} <: AbstractDefaultProvider
    value::Value
end

"""A runtime model parameter whose storage is determined by scientific process slots.

The stable parameter name is the key in the enclosing `parameters` NamedTuple. Scalar,
vector, and matrix storage are inferred from the slots that bind the parameter and their
realized process applicability; process slots therefore determine the storage axes.
"""
struct Parameter{Default<:AbstractDefaultProvider}
    default::Default
end

"""Define a runtime parameter with a literal constant default."""
Parameter(default) = Parameter(ConstantDefault(default))

"""A construction-only parameter used to derive one or more runtime parameters.

`ConstructionParameter` values are materialized during setup but are not stored in the runtime
biogeochemistry. Shaped construction parameters use `axes=:plankton`; omitting `axes` defines a
scalar construction parameter.
"""
struct ConstructionParameter{Default<:AbstractDefaultProvider,Axes}
    default::Default
    axes::Axes
end

function ConstructionParameter(
    default::Default; axes=nothing
) where {Default<:AbstractDefaultProvider}
    (isnothing(axes) || axes === :plankton) ||
        throw(ArgumentError("ConstructionParameter axes must be `nothing` or `:plankton`"))
    return ConstructionParameter{Default,typeof(axes)}(default, axes)
end

"""Define a construction-only parameter with a literal constant default."""
function ConstructionParameter(default; axes=nothing)
    return ConstructionParameter(ConstantDefault(default); axes)
end

"""Derive a parameter default from other resolved parameters.

`deriver` is a setup-time strategy object. Custom derivers implement [`derive_default`](@ref)
or [`prepare_default`](@ref) when the derivation uses realized storage metadata.
`deps` names ordinary runtime parameters and/or construction-only
[`ConstructionParameter`](@ref) values available to the derivation. Dependencies must be non-derived parameters.
Use a tuple of names, or a named tuple associating vector dependencies with dimensions
of the derived output, for example `deps=(; preference=1, protection=2)` for a
consumer-by-prey matrix. A dimension identifies applicable SizeClasses for scientific
input selection; `nothing` leaves the full dependency storage axis available.
Evaluation follows materialization of direct defaults and explicit overrides.
Construction-trait evaluation recomputes affected derived defaults at fixed model
structure; explicitly overridden outputs stay fixed.
"""
struct DerivedDefault{Deriver,Dependencies<:NamedTuple} <: AbstractDefaultProvider
    deriver::Deriver
    deps::Dependencies
end

function DerivedDefault(deriver; deps=())
    if deps isa Tuple
        all(dep -> dep isa Symbol, deps) && allunique(deps) ||
            throw(ArgumentError("deps must contain distinct parameter names."))
        deps = NamedTuple{deps}(map(_ -> nothing, deps))
    end
    deps isa NamedTuple &&
    all(axis -> isnothing(axis) || (axis isa Int && axis > 0), values(deps)) || throw(
        ArgumentError(
            "deps must declare parameter names with positive output dimensions or nothing.",
        ),
    )
    return DerivedDefault(deriver, deps)
end

"""Compute a value for a [`DerivedDefault`](@ref) provider.

Concrete derivers receive the owning model source, construction context, and a
`NamedTuple` containing exactly the dependencies declared by `deps`. The owner is a
registered model family for named models and the authored `ModelDefinition` for direct
construction. Derivation runs on the host at construction and may run again for
updated construction traits. Treat dependency values and retained context as read-only.
Derivers used in trait sensitivity must support Enzyme
differentiation of their numerical operations.
"""
function derive_default(deriver, owner, context, params::NamedTuple)
    return throw(ArgumentError("derive_default is not implemented for $(typeof(deriver))."))
end

"""Prepare a numerical kernel for a [`DerivedDefault`](@ref) provider.

Called once after realization of the model structure. `owner` is the model family or
`ModelDefinition`, `layout` is the fixed realized layout, and `parameter` is a
`NamedTuple` with `name`, `storage_shape` and `storage_labels` from the parameter
plan. Return a callable `kernel(params::NamedTuple)` where `params` contains exactly
the dependencies declared by `deps` in their declared order.

Specialize this method to resolve structural axes and indices once, and capture only
those prepared constants in the kernel. This keeps subsequent active-trait updates
and differentiation focused on numerical operations. Simple providers can implement
[`derive_default`](@ref) instead; the fallback below invokes it for each evaluation.
"""
function prepare_default(deriver, owner, layout, parameter)
    return params -> derive_default(deriver, owner, layout, params)
end

"""Indicates that a parameter has no default value.

The parameter must be supplied by an override before construction can complete.
"""
struct NoDefault <: AbstractDefaultProvider end

"""Default provider for a diameter-indexed vector parameter.

The provider materializes `value` over the parameter's realized storage labels. For
slot-bound [`Parameter`](@ref) values those labels come from process applicability; for a
[`ConstructionParameter`](@ref) they come from its explicit construction axis.
"""
struct DiameterIndexedVectorDefault{Value,Fallback} <: AbstractDefaultProvider
    value::Value
    default::Fallback
end

DiameterIndexedVectorDefault(value; default) = DiameterIndexedVectorDefault(value, default)

"""Return the keyed parameter definitions owned by a model family or direct source."""
parameter_definitions(source) = (;)
