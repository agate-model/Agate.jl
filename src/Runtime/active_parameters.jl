import Adapt

"""Array view for one selected active parameter leaf.

`base` is the stored parameter value and `p` is the external active parameter
vector. `slots` encodes the selected indices and active-vector positions in a `Val`.
"""
struct ActiveParameterArray{BaseArray,ActiveVector,Slots,T,N} <: AbstractArray{T,N}
    base::BaseArray
    p::ActiveVector
    slots::Slots
end

@inline function ActiveParameterArray(
    base::BaseArray, p::ActiveVector, slots::Slots
) where {BaseArray,ActiveVector,Slots}
    T = promote_type(eltype(BaseArray), eltype(ActiveVector))
    N = ndims(BaseArray)
    return ActiveParameterArray{BaseArray,ActiveVector,Slots,T,N}(base, p, slots)
end

@inline Base.size(a::ActiveParameterArray) = size(a.base)
@inline Base.axes(a::ActiveParameterArray) = axes(a.base)

# Julia converts linear indices to the same N coordinates used by the active slots.
@inline function Base.getindex(
    a::ActiveParameterArray{BaseArray,ActiveVector,Val{Slots},T,N}, indices::Vararg{Int,N}
) where {BaseArray,ActiveVector,Slots,T,N}
    @boundscheck checkbounds(a, indices...)
    @inbounds for (selected_indices, active_index) in Slots
        selected_indices == indices && return a.p[active_index]
    end
    return @inbounds a.base[indices...]
end

@inline parameter_at(a, ::Val{Indices}) where {Indices} = @inbounds a[Indices...]

# Compiled operands already carry their indices in their types. Resolve the
# active slot at specialization time, leaving only a numerical load in the RHS.
@inline @generated function parameter_at(
    a::ActiveParameterArray{BaseArray,ActiveVector,Val{Slots}}, ::Val{Indices}
) where {BaseArray,ActiveVector,Slots,Indices}
    for (selected_indices, active_index) in Slots
        selected_indices == Indices && return :(@inbounds a.p[$active_index])
    end
    return :(@inbounds a.base[$(Indices...)])
end

@inline function active_parameter_leaf(value, p, selector::Val{Selection}) where {Selection}
    Selection isa Integer && return p[Selection]
    return ActiveParameterArray(value, p, selector)
end

"""Parameter container that overrides selected parameter fields from `p`."""
struct ActiveParameters{BaseParameters,ActiveVector,ActiveMap}
    base::BaseParameters
    p::ActiveVector
    map::ActiveMap
end

@inline Base.propertynames(ap::ActiveParameters) = propertynames(getfield(ap, :base))

@inline function Base.getproperty(ap::ActiveParameters, name::Symbol)
    base = getfield(ap, :base)
    p = getfield(ap, :p)
    active_map = getfield(ap, :map)

    if hasproperty(active_map, name)
        selector = getproperty(active_map, name)
        value = getproperty(base, name)
        return active_parameter_leaf(value, p, selector)
    end

    # Scientific parameter names take precedence over wrapper fields.
    if (name === :base || name === :p || name === :map) && !hasproperty(base, name)
        return getfield(ap, name)
    end
    return getproperty(base, name)
end

"""Oceananigans/OceanBioME-compatible BGC wrapper with external active parameters."""
struct ParameterizedBGC{BGC,Parameters} <: AbstractContinuousFormBiogeochemistry
    bgc::BGC
    parameters::Parameters
end

@inline function Base.propertynames(bgc_p::ParameterizedBGC, private::Bool=false)
    names = propertynames(getfield(bgc_p, :bgc), private)
    return private ? (:bgc, names...) : names
end

@inline Base.getproperty(bgc_p::ParameterizedBGC, name::Symbol) = begin
    name === :bgc && return getfield(bgc_p, :bgc)
    name === :parameters && return getfield(bgc_p, :parameters)
    return getproperty(getfield(bgc_p, :bgc), name)
end

@inline Adapt.adapt_structure(to, a::ActiveParameterArray) = ActiveParameterArray(
    Adapt.adapt(to, a.base), Adapt.adapt(to, a.p), Adapt.adapt(to, a.slots)
)

@inline Adapt.adapt_structure(to, ap::ActiveParameters) = ActiveParameters(
    Adapt.adapt(to, getfield(ap, :base)),
    Adapt.adapt(to, getfield(ap, :p)),
    Adapt.adapt(to, getfield(ap, :map)),
)

@inline Adapt.adapt_structure(to, bgc_p::ParameterizedBGC) =
    ParameterizedBGC(Adapt.adapt(to, bgc_p.bgc), Adapt.adapt(to, bgc_p.parameters))

@inline function evaluate_tendency(bgc, ::Val{Tracer}, x, y, z, t, args...) where {Tracer}
    hasfield(typeof(bgc.equations), Tracer) || return zero(t)
    equation = getfield(bgc.equations, Tracer)
    return equation(bgc, x, y, z, t, args...)
end

@inline function (bgc_p::ParameterizedBGC)(val_name::Val, args...)
    return evaluate_tendency(bgc_p, val_name, args...)
end

# Runtime vector layout and validation metadata, prepared on the host.
struct RuntimeParameterSet{Map,Values,Axes,Baseline,StaticMap}
    map::Map
    labels::Tuple{Vararg{String}}
    values::Values
    axes::Axes
    baseline::Baseline
    static_map::StaticMap
end

static_active_selection(index::Integer) = Val(index)
function static_active_selection(slots::Tuple)
    return Val(Tuple((slot.indices, slot.active_index) for slot in slots))
end

function RuntimeParameterSet(map, labels, values, axes, baseline)
    # Retain the ordinary map for validation and runtime vector gathering.
    # The static map has no runtime index payload and is prepared outside AD.
    static_map = Base.map(static_active_selection, map)
    return RuntimeParameterSet(map, labels, values, axes, baseline, static_map)
end

Base.length(runtime::RuntimeParameterSet) = length(runtime.values)
Base.isempty(runtime::RuntimeParameterSet) = isempty(runtime.values)

"""Selected independent parameters and their mapping to runtime values.

Returned by [`active_parameters`](@ref). `labels` and `values` describe the
selected inputs. `parameter_map` maps their values to the flat runtime vector
in `runtime_parameters.labels` order. For independent runtime entries the map
is `identity`. Use [`realize_parameters`](@ref) to obtain runtime values for
[`parameterized`](@ref) or [`ode_problem`](@ref).
"""
struct ActiveParameterSet{RuntimeSet,Values,Labels,Map,Validation}
    runtime_parameters::RuntimeSet
    values::Values
    labels::Labels
    parameter_map::Map
    validation::Validation
end

function ActiveParameterSet(runtime::RuntimeParameterSet)
    return ActiveParameterSet(runtime, runtime.values, runtime.labels, identity, nothing)
end

Base.length(active::ActiveParameterSet) = length(active.values)
Base.isempty(active::ActiveParameterSet) = isempty(active.values)

_runtime_selection(active::ActiveParameterSet) = active.runtime_parameters
_runtime_selection(active) = active

"""
    realize_parameters(active, input_values) -> runtime_values

Map selected input values into `active.runtime_parameters.labels` order.
The input must be a one-based vector with `length(active)` entries.
For independent runtime entries this returns the input vector unchanged.
`parameterized` and `ode_problem` check parameter domains and coupled
constraints. For non-identity parameter maps, use finite inputs with the
same floating-point precision as `active.values`. ForwardDiff dual numbers
carry derivatives through the map when the selected relationships support them.
Realization checks the resulting runtime domains and coupled constraints.
The baseline model is unchanged.
"""
function realize_parameters(active::ActiveParameterSet, input_values::AbstractVector)
    return _realize_parameters(active.parameter_map, active, input_values)
end

function _realize_parameters(::typeof(identity), active, input_values)
    Base.require_one_based_indexing(input_values)
    length(input_values) == length(active) || throw(
        ArgumentError(
            "expected $(length(active)) input values; got $(length(input_values))"
        ),
    )
    return input_values
end

"""
    Shared(entries::Symbol...)

Select one fitted value for several entries of a vector parameter. Each name
identifies a group or individual entry on the parameter's axis. Groups are
PFTs unless the default is `ByComponent`. Entries must
be disjoint and have equal initial values. For example, use
`active_parameters(bgc; specificity=Shared(:Z_1, :Z_2))` to fit one specificity
for two consumers. Expand the input with [`realize_parameters`](@ref) before
passing it to the model.
"""
struct Shared{N}
    entries::NTuple{N,Symbol}
end

Shared(entries::Symbol...) = Shared(entries)

"""Select differentiable parameters of a constructed BGC.

Select all applicable entries with `true`, individual vector entries with SizeClass
symbols, and individual matrix entries with row-column pairs. All selections
return an [`ActiveParameterSet`](@ref). Independent runtime entries can be passed
to `parameterized` or `ode_problem` with their values unchanged.

```julia
active = active_parameters(
    bgc;
    maximum_growth_rate = true,
    detritus_remineralization = true,
    palatability_matrix = ((:Z_1, :P_1), (:Z_1, :P_2)),
)

runtime_values = copy(active.values)
parameterized(bgc, runtime_values; active_parameters = active)
```

To select allometric coefficients or construction parameters, include named
coefficient selections or construction parameter names. Selecting inputs of
live derived defaults prepares the corresponding parameter map:

```julia
active = active_parameters(
    bgc;
    maximum_growth_rate=(; prefactor=true),
    optimum_predator_prey_ratio=true,
    detritus_remineralization=true,
)
runtime_values = realize_parameters(active, active.values)
parameterized(bgc, runtime_values; active_parameters=active)
```

Use [`Shared`](@ref) to fit one value across vector entries. Coefficient selection
applies only to entries still governed by the selected law. For example,
`maximum_growth_rate=(Diatom=(prefactor=true,), exponent=true)` selects the
diatom prefactor and the fallback exponent. Construction traits
follow their declared axes and live derived outputs. Input selection and the
parameter map for derived inputs are prepared on the original CPU model;
transport settings remain fixed. Treat the configured model as the baseline and
copy the selected values before perturbing them. See [`realize_parameters`](@ref) and the spatial AD tutorials.
"""
function active_parameters end

function _direct_active_parameters(bgc, selections)
    indices = map(keys(selections), values(selections)) do name, selector
        metadata = _parameter_metadata(bgc, name)
        return _parameter_indices(name, metadata, selector)
    end
    runtime = _runtime_parameter_set(bgc, NamedTuple{keys(selections)}(indices))
    return ActiveParameterSet(runtime)
end

function _runtime_parameter_set(bgc, indices, baseline=nothing)
    labels = String[]
    selected_values = Any[]
    names = keys(indices)
    axes = NamedTuple{names}(map(name -> _parameter_metadata(bgc, name), names))
    active_map = NamedTuple{names}(
        map(names, values(indices), values(axes)) do name, selected, metadata
            return _active_parameter_entry!(
                labels,
                selected_values,
                name,
                getproperty(bgc.parameters, name),
                metadata,
                selected,
            )
        end,
    )
    baseline_runtime_values =
        isempty(selected_values) ? Float64[] : collect(promote(selected_values...))
    return RuntimeParameterSet(
        active_map, Tuple(labels), baseline_runtime_values, axes, baseline
    )
end

"""
    parameterized(bgc, p; active_parameters=nothing)

Return an Oceananigans/OceanBioME-compatible BGC wrapper whose selected
runtime parameters are read from the flat, one-based vector `p`.

This keeps the BGC structure fixed while allowing AD backends and external
solvers to differentiate with respect to `p`. When `active_parameters` is
provided, pass the [`ActiveParameterSet`](@ref) returned by [`active_parameters`](@ref)
and supply the realized runtime vector in `p`. Use [`realize_parameters`](@ref)
when the selected inputs require realization.
"""
function parameterized(bgc, p; active_parameters=nothing)
    active_map = _validated_active_map(bgc, p, active_parameters)
    bgc = _runtime_bgc(bgc)
    parameters = ActiveParameters(bgc.parameters, p, active_map)
    return ParameterizedBGC(bgc, parameters)
end

# Construction specializes this hook to discard setup-only parameter provenance.
_runtime_bgc(bgc) = bgc

function _compatible_selection(source, target, selection)
    target.runtime_bound && source.axes == target.axes || return false
    source.derived_runtime_parameters == target.derived_runtime_parameters || return false
    selection isa Integer && return true
    same_edges = source.applicability === target.applicability
    same_edges && source.labels === target.labels && return true
    for slot in selection
        labels = map(getindex, source.labels, slot.indices)
        for (axis, index, label) in zip(target.labels, slot.indices, labels)
            get(axis, index, nothing) == label || return false
        end
        !same_edges && labels ∉ target.applicability && return false
    end
    return true
end

function _validate_runtime_selection(bgc, checked, runtime)
    if !isnothing(runtime.baseline)
        metadata = bgc.metadata
        baseline = if hasproperty(metadata, :parameter_inputs)
            metadata.parameter_inputs.baseline
        else
            nothing
        end
        if runtime.baseline !== baseline && !isequal(runtime.baseline, baseline)
            throw(
                ArgumentError(
                    "parameter map does not match this model; rebuild active_parameters " *
                    "on its CPU baseline and call realize_parameters again",
                ),
            )
        end
    end

    # Align target metadata with the map and source axes before iterating.
    # Dynamic metadata lookups in this loop can fail during Enzyme reverse mode.
    names = keys(runtime.map)
    isempty(names) && return nothing
    targets = _parameter_metadata(bgc, names)
    selections = zip(names, values(runtime.map), values(runtime.axes), values(targets))
    for (name, selection, source, target) in selections
        if source !== target && !_compatible_selection(source, target, selection)
            throw(ArgumentError("reselect active parameter :$name on the target model"))
        end
        slots = selection isa Integer ? ((; active_index=selection),) : selection
        domains = if source.domains == target.domains
            source.domains
        else
            (source.domains..., target.domains...)
        end
        for slot in slots, domain in domains
            index = slot.active_index
            parameter_domain_valid(checked[index], domain) && continue
            throw(
                ArgumentError(
                    "runtime parameter $(runtime.labels[index]) must satisfy " *
                    "domain :$domain; got $(checked[index])",
                ),
            )
        end
    end
    return nothing
end

function _validated_active_map(bgc, p, active_parameters)
    runtime_parameters = _runtime_selection(active_parameters)
    expected_length = runtime_parameters === nothing ? 0 : length(runtime_parameters)

    active_map = runtime_parameters === nothing ? (;) : runtime_parameters.static_map
    if p === nothing
        expected_length == 0 || throw(
            ArgumentError(
                "`p` must be provided when `active_parameters` selects $expected_length parameter$(expected_length == 1 ? "" : "s").",
            ),
        )
        return active_map
    end

    p isa AbstractVector ||
        throw(ArgumentError("`p` must be a flat AbstractVector; got $(typeof(p))."))
    Base.require_one_based_indexing(p)
    if expected_length == 0
        isempty(p) ||
            throw(ArgumentError("`p` is non-empty but no active parameters were selected."))
    elseif length(p) != expected_length
        throw(
            ArgumentError(
                "`p` has length $(length(p)); expected $expected_length runtime parameter$(expected_length == 1 ? "" : "s").",
            ),
        )
    end

    isnothing(runtime_parameters) && return active_map
    checked = p isa Array ? p : collect(p)
    _validate_runtime_selection(bgc, checked, runtime_parameters)

    metadata = getproperty(bgc, :metadata)
    constraints =
        hasproperty(metadata, :parameter_constraints) ? metadata.parameter_constraints : ()
    inputs = hasproperty(metadata, :parameter_inputs) ? metadata.parameter_inputs : (;)
    base = get(inputs, :host_parameters, bgc.parameters)
    parameters = ActiveParameters(base, checked, active_map)
    validate_parameter_constraints(parameters, constraints, runtime_parameters.map)
    return active_map
end

# Resolve labels against the realized storage once, before preparing numerical maps.
# Scalars are represented by the single empty index tuple.
function _parameter_indices(name, metadata, selector; applicable=nothing)
    selector isa NamedTuple && throw(
        ArgumentError(
            "Nested active-parameter selections are not supported for $name; " *
            "select the flat runtime parameter directly.",
        ),
    )
    naxes = metadata.naxes
    if naxes == 0
        selector === true ||
            throw(ArgumentError("select scalar parameter :$name with true"))
        return ((),)
    end
    if isnothing(applicable)
        applicable = naxes == 1 ? only(metadata.labels) : metadata.applicability
    end
    if selector === true
        selector = applicable
    else
        selector isa Tuple && allunique(selector) || throw(
            ArgumentError(
                "select distinct entries of :$name with true or a tuple of labels"
            ),
        )
        label_type = naxes == 1 ? Symbol : NTuple{naxes,Symbol}
        for entry in selector
            entry isa label_type && entry in applicable || throw(
                ArgumentError(
                    "entry $entry is not applicable to :$name; expected one of $applicable",
                ),
            )
        end
    end
    return map(selector) do entry
        labels = naxes == 1 ? (entry,) : entry
        return map(metadata.labels, labels) do axis, label
            return findfirst(==(label), axis)
        end
    end
end

function _push_active_value!(labels, values, label, value)
    push!(labels, label)
    push!(values, value)
    return length(values)
end

# Both independent inputs and runtime outputs use the same labelled flat storage.
function _active_parameter_entry!(labels, values, name, value, metadata, indices)
    if metadata.naxes == 0
        value isa Number || throw(ArgumentError("parameter :$name must be scalar"))
        return _push_active_value!(labels, values, string(name), value)
    end
    value isa AbstractArray && ndims(value) == metadata.naxes ||
        throw(ArgumentError("parameter :$name must have $(metadata.naxes) dimensions"))
    return map(indices) do index
        entities = map(getindex, metadata.labels, index)
        label = if metadata.naxes == 1
            "$name.$(only(entities))"
        else
            "$name[$(join(entities, ", "))]"
        end
        active_index = _push_active_value!(labels, values, label, value[index...])
        return (; indices=index, active_index)
    end
end

@inline function _parameter_metadata(bgc, selection::Union{Symbol,Tuple})
    metadata = getproperty(bgc, :metadata)
    metadata === nothing && throw(ArgumentError("Model has no parameter metadata."))
    axes = metadata.parameter_axes
    names = selection isa Symbol ? (selection,) : selection
    for name in names
        hasproperty(axes, name) ||
            throw(ArgumentError("Unknown active parameter path: $name."))
    end
    return axes[selection]
end
