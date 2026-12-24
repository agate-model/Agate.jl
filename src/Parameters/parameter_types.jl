using ..Library.Allometry: AllometricParam

export AbstractDefaultProvider
export Parameter
export ConstructionParameter
export parameter_definitions
export DerivedDefault
export NoDefault
export ByPFT
export ByComponent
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

"""A runtime model parameter whose storage is determined by scientific process requirements.

The stable parameter name is the key in the enclosing `parameters` NamedTuple. Scalar,
vector, and matrix storage are inferred from the requirements that bind the parameter and their
realized process applicability; process requirements therefore determine the storage axes.
"""
struct Parameter{Default<:AbstractDefaultProvider}
    default::Default
end

"""Define a runtime parameter with a literal constant default."""
Parameter(default) = Parameter(ConstantDefault(default))

"""A construction-only parameter used to derive one or more runtime parameters.

`ConstructionParameter` values are materialized during setup and retained in host scientific
metadata, separately from the runtime parameter storage. Omitting `axes` defines a scalar. Use `axes=:plankton` for all realized
SizeClasses, or an axis of a dependent runtime parameter (for example `axes=:consumer`
or `axes=:resource`) to store values only for the entities on that axis. Shared inputs
span the union of the matching axes of their dependent parameters.
"""
struct ConstructionParameter{Default<:AbstractDefaultProvider,Axes}
    default::Default
    axes::Axes
end

function ConstructionParameter(
    default::Default; axes=nothing
) where {Default<:AbstractDefaultProvider}
    (isnothing(axes) || axes isa Symbol) ||
        throw(ArgumentError("ConstructionParameter axes must be `nothing` or a Symbol"))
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
Declare these names as a tuple. Each dependency's own definition determines its storage axes.
Evaluation follows materialization of direct defaults and explicit overrides.
Construction-trait evaluation recomputes affected derived defaults at fixed model
structure; explicitly overridden outputs stay fixed.
"""
struct DerivedDefault{Deriver,Dependencies<:Tuple} <: AbstractDefaultProvider
    deriver::Deriver
    deps::Dependencies
end

function DerivedDefault(deriver; deps=())
    deps isa Tuple && all(dep -> dep isa Symbol, deps) && allunique(deps) ||
        throw(ArgumentError("deps must be a tuple of distinct parameter names."))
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
`NamedTuple` with `name`, `storage_shape`, `storage_labels` and `dependency_labels`
from the parameter plan. `dependency_labels` maps each declared dependency to its
realized storage labels (one tuple per axis). Return a callable `kernel(params::NamedTuple)`
where `params` contains exactly the dependencies declared by `deps` in their declared order.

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

_group_value(x) = x isa AllometricParam || (x isa Real && !(x isa Bool) && isfinite(x))

struct GroupedDefault{Scope,Fallback,Values} <: AbstractDefaultProvider
    fallback::Fallback
    values::Values

    function GroupedDefault{Scope}(fallback; groups...) where {Scope}
        entries = values(groups)
        all(_group_value, (fallback, entries...)) || throw(
            ArgumentError(
                "group defaults must be finite real numbers or AllometricParam laws"
            ),
        )
        return new{Scope,typeof(fallback),typeof(entries)}(fallback, entries)
    end
end

"""
    ByPFT(fallback; pft=value, ...)

Set vector defaults by plankton functional type. Each value may be a finite
number or an allometric law. Only entries governed by a law need diameters.
Unlisted classes and pools receive `fallback`. A declared PFT omitted from a
smaller configuration contributes no entries.

A named override replaces a group's default. An exact class value takes
precedence over the group, and a whole-vector override replaces all defaults.
Use [`ByComponent`](@ref) for traits that persist across changes in PFT names.
"""
const ByPFT = GroupedDefault{:pft}

"""
    ByComponent(fallback; component=value, ...)

Like [`ByPFT`](@ref), but a group is a logical model component. Its defaults,
named overrides and coefficient selections cover all its realized size classes,
even when the component is split into multiple PFTs. Exact class overrides
remain available.
"""
const ByComponent = GroupedDefault{:component}

"""Default provider for a diameter-indexed vector parameter.

The provider materializes `value` over the parameter's realized storage labels. For
requirement-bound [`Parameter`](@ref) values those labels come from process applicability; for a
[`ConstructionParameter`](@ref) they come from its explicit construction axis.
"""
struct DiameterIndexedVectorDefault{Value,Fallback} <: AbstractDefaultProvider
    value::Value
    default::Fallback
end

DiameterIndexedVectorDefault(value; default) = DiameterIndexedVectorDefault(value, default)

"""Return the keyed parameter definitions owned by a model family or direct source."""
parameter_definitions(source) = (;)

# Keep the configured precision for ordinary floats. A real scalar such as a
# dual number can carry derivatives if it can also represent the baseline.
@inline function _parameter_scalar_type(::Type{T}, ::Type{S}) where {T,S}
    if S <: Real && !(S <: AbstractFloat) && isconcretetype(S) && promote_type(T, S) === S
        return S
    end
    return T
end
