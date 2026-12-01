import Adapt

"""Array view for one selected active parameter leaf.

`base` is the stored parameter value and `p` is the external active parameter
vector. `slots` encodes the selected indices and active-vector positions in a `Val`.
"""
struct ActiveParameterArray{BaseArray,ActiveVector,Slots}
    base::BaseArray
    p::ActiveVector
    slots::Slots
end

@inline Base.length(a::ActiveParameterArray) = length(a.base)
@inline Base.size(a::ActiveParameterArray) = size(a.base)
@inline Base.axes(a::ActiveParameterArray) = axes(a.base)
@inline Base.eachindex(a::ActiveParameterArray) = eachindex(a.base)

@inline function Base.eltype(
    ::Type{<:ActiveParameterArray{BaseArray,ActiveVector}}
) where {BaseArray,ActiveVector}
    return promote_type(eltype(BaseArray), eltype(ActiveVector))
end

@inline function Base.getindex(
    a::ActiveParameterArray{B,P,Val{Slots}}, indices::Vararg{Int,N}
) where {B,P,Slots,N}
    @inbounds for (selected_indices, active_index) in Slots
        selected_indices == indices && return a.p[active_index]
    end
    return a.base[indices...]
end

@inline parameter_at(a, ::Val{Indices}) where {Indices} = @inbounds a[Indices...]

# Compiled operands already carry their indices in their types. Resolve the
# active slot at specialization time, leaving only a numerical load in the RHS.
@inline @generated function parameter_at(
    a::ActiveParameterArray{B,P,Val{Slots}}, ::Val{Indices}
) where {B,P,Slots,Indices}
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

@inline function evaluate_tendency(
    bgc_p::ParameterizedBGC, ::Val{Tracer}, x, y, z, t, args...
) where {Tracer}
    hasfield(typeof(bgc_p.bgc.equations), Tracer) || return zero(t)
    equation = getfield(bgc_p.bgc.equations, Tracer)
    return equation(bgc_p, x, y, z, t, args...)
end

@inline function evaluate_tendency(bgc, ::Val{Tracer}, x, y, z, t, args...) where {Tracer}
    hasfield(typeof(bgc.equations), Tracer) || return zero(t)
    equation = getfield(bgc.equations, Tracer)
    return equation(bgc, x, y, z, t, args...)
end

@inline function (bgc_p::ParameterizedBGC)(val_name::Val, args...)
    return evaluate_tendency(bgc_p, val_name, args...)
end

"""Selected active parameters for a BGC.

Returned by [`active_parameters`](@ref). `labels` names the flat-vector entries,
and `values` stores the corresponding values from the BGC used to create the set.
"""
struct ActiveParameterSet{Map,Values,Domains,StaticMap}
    map::Map
    labels::Tuple{Vararg{String}}
    values::Values
    domains::Domains
    static_map::StaticMap
end

static_active_selection(index::Integer) = Val(index)
function static_active_selection(slots::Tuple)
    return Val(Tuple((slot.indices, slot.active_index) for slot in slots))
end

function ActiveParameterSet(map, labels, values, domains)
    # Retain the ordinary map for validation and numerical trait gathering.
    # The static map has no runtime index payload and is prepared outside AD.
    static_map = Base.map(static_active_selection, map)
    return ActiveParameterSet(map, labels, values, domains, static_map)
end

Base.length(active::ActiveParameterSet) = length(active.values)
Base.isempty(active::ActiveParameterSet) = isempty(active.values)

"""Return selected BGC parameters as a labelled flat-vector parameter set.

The keyword arguments follow the structure of `bgc.parameters`. Scalar
parameters are selected with `true`, vector parameters with tracer symbols, and
matrix parameters with row-column tracer pairs.

```julia
active = active_parameters(
    bgc;
    maximum_growth_rate = (:P_1, :P_2),
    detritus_remineralization = true,
    palatability_matrix = ((:Z_1, :P_1), (:Z_1, :P_2)),
)

θ = copy(active.values)
parameterized(bgc, θ; active_parameters = active)
```
"""
function active_parameters(bgc; kwargs...)
    active_index = Ref(1)
    labels = String[]
    values = Any[]
    active_map = active_parameter_map!(
        labels, values, bgc, (), bgc.parameters, (; kwargs...), active_index
    )
    active_values = isempty(values) ? Float64[] : collect(promote(values...))
    names = keys(active_map)
    domains = NamedTuple{names}(map(name -> _parameter_metadata(bgc, name).domains, names))
    return ActiveParameterSet(active_map, Tuple(labels), active_values, domains)
end

"""
    parameterized(bgc, p; active_parameters=nothing)

Return an Oceananigans/OceanBioME-compatible BGC wrapper whose selected
runtime parameters are read from the flat, one-based vector `p`.

This keeps the BGC structure fixed while allowing AD backends and external
solvers to differentiate with respect to `p`. When `active_parameters` is
provided, it should be the [`ActiveParameterSet`](@ref) returned by
[`active_parameters`](@ref).
"""
function parameterized(bgc, p; active_parameters=nothing)
    validate_active_parameters(bgc, p, active_parameters)
    active_map = active_parameters === nothing ? (;) : active_parameters.static_map
    parameters = ActiveParameters(bgc.parameters, p, active_map)
    return ParameterizedBGC(bgc, parameters)
end

function validate_active_parameters(bgc, p, active_parameters)
    nactive = active_parameters === nothing ? 0 : length(active_parameters)

    if p === nothing
        nactive == 0 || throw(
            ArgumentError(
                "`p` must be provided when `active_parameters` selects $nactive parameter$(nactive == 1 ? "" : "s").",
            ),
        )
        return nothing
    end

    p isa AbstractVector ||
        throw(ArgumentError("`p` must be a flat AbstractVector; got $(typeof(p))."))
    Base.require_one_based_indexing(p)
    if nactive == 0
        isempty(p) ||
            throw(ArgumentError("`p` is non-empty but no active parameters were selected."))
    elseif length(p) != nactive
        throw(
            ArgumentError(
                "`p` has length $(length(p)); expected $nactive active parameter$(nactive == 1 ? "" : "s").",
            ),
        )
    end

    isnothing(active_parameters) && return nothing
    checked = p isa Array ? p : collect(p)
    for (name, selection) in pairs(active_parameters.map)
        domains = getproperty(active_parameters.domains, name)
        indices = if selection isa Integer
            (selection,)
        else
            Tuple(slot.active_index for slot in selection)
        end
        for index in indices, domain in domains
            parameter_domain_valid(checked[index], domain) && continue
            throw(
                ArgumentError(
                    "active parameter $(active_parameters.labels[index]) must satisfy " *
                    "domain :$domain; got $(checked[index])",
                ),
            )
        end
    end

    metadata = getproperty(bgc, :metadata)
    constraints =
        hasproperty(metadata, :parameter_constraints) ? metadata.parameter_constraints : ()
    parameters = ActiveParameters(bgc.parameters, checked, active_parameters.static_map)
    validate_parameter_constraints(parameters, constraints)
    return nothing
end

function active_parameter_map!(
    labels, values, bgc, path::Tuple, container, selections::NamedTuple, active_index
)
    entries = Pair{Symbol,Any}[]

    for (name, selection) in pairs(selections)
        entry_path = (path..., name)
        validate_runtime_active_parameter(bgc, entry_path)
        hasproperty(container, name) || throw(
            ArgumentError(
                "Runtime parameter storage is missing $(path_label(entry_path))."
            ),
        )
        value = getproperty(container, name)
        slots = active_parameter_entry!(
            labels, values, bgc, entry_path, value, selection, active_index
        )
        push!(entries, name => slots)
    end

    return (; entries...)
end

function active_parameter_entry!(
    labels, values, bgc, path::Tuple, value, selected::Bool, active_index
)
    selected || throw(ArgumentError("Boolean active parameter selections must be true."))
    value isa Number || throw(
        ArgumentError(
            "Scalar active selector for $(path_label(path)) is not supported because the stored parameter is not scalar.",
        ),
    )
    return push_active_value!(labels, values, active_index, path_label(path), value)
end

function active_parameter_entry!(
    labels, values, bgc, path::Tuple, value, selection::NamedTuple, active_index
)
    return throw(
        ArgumentError(
            "Nested active-parameter selections are not supported for $(path_label(path)); " *
            "select the flat runtime parameter directly.",
        ),
    )
end

function active_parameter_entry!(
    labels, values, bgc, path::Tuple, value, selection::Tuple, active_index
)
    isempty(selection) && return ()

    if all(item -> item isa Symbol, selection)
        return vector_active_parameter_entry!(
            labels, values, bgc, path, value, selection, active_index
        )
    elseif all(is_pair_selection, selection)
        return matrix_active_parameter_entry!(
            labels, values, bgc, path, value, selection, active_index
        )
    end

    return throw(
        ArgumentError(
            "Active parameter tuple selections must contain tracer symbols, such as (:P_1, :P_2), " *
            "or row-column tracer pairs, such as ((:Z_1, :P_1), (:Z_1, :P_2)).",
        ),
    )
end

function push_active_value!(labels, values, active_index, label, value)
    index = active_index[]
    active_index[] += 1
    push!(labels, label)
    push!(values, value)
    return index
end

function push_active_slot!(entries, labels, values, active_index, label, value, indices)
    index = push_active_value!(labels, values, active_index, label, value)
    push!(entries, (; indices, active_index=index))
    return nothing
end

function is_pair_selection(item)
    return item isa Tuple && length(item) == 2 && item[1] isa Symbol && item[2] isa Symbol
end
path_label(path::Tuple) = join(string.(path), ".")

function vector_active_parameter_entry!(
    labels, values, bgc, path::Tuple, value, selection::Tuple, active_index
)
    allunique(selection) || throw(
        ArgumentError(
            "Vector active selector for $(path_label(path)) contains duplicate entities.",
        ),
    )
    value isa AbstractVector || throw(
        ArgumentError(
            "Vector active selector for $(path_label(path)) is not supported because the stored parameter is not a vector.",
        ),
    )

    entries = []
    for tracer in selection
        index = parameter_label_index(bgc, only(path), 1, tracer)
        push_active_slot!(
            entries,
            labels,
            values,
            active_index,
            "$(path_label(path)).$(tracer)",
            value[index],
            (index,),
        )
    end

    return Tuple(entries)
end

function matrix_active_parameter_entry!(
    labels, values, bgc, path::Tuple, value, selection::Tuple, active_index
)
    allunique(selection) || throw(
        ArgumentError(
            "Matrix active selector for $(path_label(path)) contains duplicate row-column pairs.",
        ),
    )
    value isa AbstractMatrix || throw(
        ArgumentError(
            "Matrix active selector for $(path_label(path)) is not supported because the stored parameter is not a matrix.",
        ),
    )

    entries = []
    metadata = _parameter_metadata(bgc, only(path))
    for (row, column) in selection
        (row, column) in metadata.applicability || throw(
            ArgumentError(
                "Interaction ($row, $column) is not modeled for parameter :$(only(path)).",
            ),
        )
        indices = (
            parameter_label_index(bgc, only(path), 1, row),
            parameter_label_index(bgc, only(path), 2, column),
        )
        push_active_slot!(
            entries,
            labels,
            values,
            active_index,
            "$(path_label(path))[$row, $column]",
            value[indices...],
            indices,
        )
    end

    return Tuple(entries)
end

function _parameter_metadata(bgc, name::Symbol)
    metadata = getproperty(bgc, :metadata)
    metadata === nothing && throw(ArgumentError("Model has no parameter metadata."))
    axes = metadata.parameter_axes
    hasproperty(axes, name) || throw(ArgumentError("Unknown active parameter path: $name."))
    return getproperty(axes, name)
end

function validate_runtime_active_parameter(bgc, path::Tuple)
    length(path) == 1 || throw(
        ArgumentError(
            "Nested active-parameter paths are not supported; runtime parameter storage is flat.",
        ),
    )
    name = only(path)
    metadata = _parameter_metadata(bgc, name)
    metadata.runtime_bound && return nothing

    targets = metadata.derived_runtime_parameters
    detail = if isempty(targets)
        ""
    else
        " It is used to derive runtime parameter" *
        (length(targets) == 1 ? " " : "s ") *
        join(":" .* string.(targets), ", ") *
        "."
    end
    return throw(
        ArgumentError(
            "Active parameter :$name is construction-only and is not stored in the runtime BGC." *
            detail,
        ),
    )
end

function parameter_label_index(bgc, parameter::Symbol, dimension::Int, label::Symbol)
    metadata = _parameter_metadata(bgc, parameter)
    1 <= dimension <= length(metadata.labels) ||
        throw(ArgumentError("parameter :$parameter has no storage dimension $dimension"))
    labels = metadata.labels[dimension]
    index = findfirst(==(label), labels)
    index === nothing && throw(
        ArgumentError(
            "Unknown realized entity :$label for parameter :$parameter; expected one of $(labels).",
        ),
    )
    return index
end
