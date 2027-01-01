using ..Components: has_default_pft

using ..Parameters:
    AllometricPalatability,
    BroadcastConsumerAcrossResources,
    InteractionMatrix,
    ByComponent,
    GroupedDefault,
    _default_provider,
    _group_value,
    ConstantDefault,
    DerivedDefault,
    NoDefault,
    prepare_default

using ..Processes:
    planned_parameter,
    runtime_parameter_values,
    parameter_constraints,
    validate_realized_parameters

using ..Library.Allometry: AbstractParamDef, AllometricParam, resolve_param

function validate_parameter_value(
    parameter, value, ::Type{T}; derived::Bool=false
) where {T<:Real}
    naxes = parameter.naxes
    name = parameter.name
    shape = parameter.storage_shape

    if naxes == 0
        value isa Bool && return nothing
        value isa Number ||
            throw(ArgumentError("parameter :$name must be scalar; got $(typeof(value))."))
        if derived && typeof(value) !== T
            throw(
                ArgumentError(
                    "derived default :$name must have type $(T); got $(typeof(value)). No implicit casting is performed.",
                ),
            )
        end
        return nothing
    elseif naxes == 1
        value isa AbstractVector ||
            throw(ArgumentError("parameter :$name must be a vector; got $(typeof(value))."))
        length(value) == only(shape) || throw(
            ArgumentError(
                "parameter :$name must have length $(only(shape)) (got $(length(value))).",
            ),
        )
    elseif naxes == 2
        value isa AbstractMatrix ||
            throw(ArgumentError("parameter :$name must be a matrix; got $(typeof(value))."))
        size(value) == shape || throw(
            ArgumentError("parameter :$name must have size $shape (got $(size(value)))."),
        )
    else
        throw(ArgumentError("parameter :$name has an unsupported number of axes ($naxes)"))
    end

    Base.has_offset_axes(value) &&
        throw(ArgumentError("parameter :$name must use one-based indexing."))
    if derived && eltype(value) !== T
        throw(
            ArgumentError(
                "derived default :$name must have eltype $(T); got eltype $(eltype(value)). No implicit casting is performed.",
            ),
        )
    end
    return nothing
end

function validate_parameter_storage(
    plan, values::NamedTuple, ::Type{T}; derived=()
) where {T<:Real}
    for name in keys(plan.parameters)
        validate_parameter_value(
            getproperty(plan.parameters, name),
            getproperty(values, name),
            T;
            derived=name in derived,
        )
    end
    return nothing
end

function parameter_axis_names(parameter)
    parameter.naxes == 1 || throw(
        ArgumentError("parameter :$(parameter.name) does not have one vector storage axis"),
    )
    return only(parameter.storage_labels)
end

# Match on the local storage axis. A consumer or resource axis may contain only
# some of the size classes and can also contain non-plankton pools.
function _parameter_entries(name, labels, key, members; group_only=false)
    group = [label for label in members if label in labels]
    if !group_only && key in labels
        (isempty(group) || group == [key]) ||
            throw(ArgumentError("ambiguous group and entity :$key for parameter :$name"))
        return (key,)
    end
    isempty(group) && throw(
        ArgumentError(
            "no entries for :$key on parameter :$name; expected an applicable group or one of $labels",
        ),
    )
    return group
end

function _group_members(layout, provider, key)
    provider isa ByComponent && return get(layout.component_entities, key, nothing)
    indices = get(layout.pft_indices, key, nothing)
    return isnothing(indices) ? nothing : Tuple(layout.size_classes[i] for i in indices)
end

function materialize_parameter_value(
    parameter, value, ::Type{T}; from_default=false
) where {T<:Real}
    naxes = parameter.naxes
    if naxes == 0
        return value isa Bool ? value : T(value)
    elseif naxes ∉ (1, 2)
        throw(
            ArgumentError(
                "parameter :$(parameter.name) has an unsupported number of axes ($naxes)"
            ),
        )
    elseif value isa AbstractArray
        # Partial overrides and derived defaults index arrays before final validation.
        validate_parameter_value(parameter, value, T)
        eltype(value) === T && return copy(value)
        return copyto!(similar(value, T, axes(value)), value)
    elseif from_default || (value isa Real && !(value isa Bool))
        return fill(value isa Bool ? value : T(value), parameter.storage_shape)
    end
    return value
end

function validate_override_keys(plan, overrides::NamedTuple)
    for (key, value) in pairs(overrides)
        hasproperty(plan.parameters, key) ||
            throw(ArgumentError("parameters: unknown parameter key :$key."))
        value === nothing &&
            throw(ArgumentError("parameter :$key cannot be overridden with `nothing`."))
    end
    return nothing
end

@inline contains_missing(x) = x === missing

function contains_missing(x::NamedTuple)
    for v in values(x)
        contains_missing(v) && return true
    end
    return false
end

function contains_missing(x::AbstractArray)
    return any(ismissing, x)
end

function reject_missing_parameter_values(params::NamedTuple)
    for (k, v) in pairs(params)
        contains_missing(v) && throw(
            ArgumentError(
                "parameter :$k contains `missing`; all required parameters must be explicitly defined.",
            ),
        )
    end
    return nothing
end

function materialize_parameter_default(
    provider::ConstantDefault, parameter, ::Type{T}
) where {T<:Real}
    return materialize_parameter_value(parameter, provider.value, T; from_default=true)
end

function _require_allometric_diameters(parameter, diameters, indices)
    labels = only(parameter.storage_labels)
    missing_labels = Tuple(
        labels[i] for i in indices if !(
            diameters[i] isa Real &&
            isfinite(diameters[i]) &&
            diameters[i] > zero(diameters[i])
        )
    )
    isempty(missing_labels) || throw(
        ArgumentError(
            "parameter :$(parameter.name) uses an allometric definition but has no diameter metadata for SizeClasses $missing_labels; provide an explicit size structure or explicit values for those SizeClasses",
        ),
    )
    return nothing
end

# Record only live laws. Construction and coefficient updates use exactly the
# same positions, even when the remaining classes are not contiguous.
function _resolve_entries!(result, assigned, laws, parameter, group, value, indices)
    isempty(indices) && return nothing
    diameters = parameter.storage_diameters
    if value isa AllometricParam
        _require_allometric_diameters(parameter, diameters, indices)
        push!(laws, (; group, value, indices))
    end
    for i in indices
        result[i] = resolve_param(eltype(result), value, diameters[i])
        assigned[i] = true
    end
    return nothing
end

function _vector_input(
    parameter, layout, provider, overrides, components, plankton_defaults
)
    labels = parameter_axis_names(parameter)
    name = parameter.name
    T = layout.scalar_type
    laws = NamedTuple[]
    grouped = provider isa GroupedDefault
    result = if grouped
        Vector{T}(undef, length(labels))
    else
        materialize_parameter_default(provider, parameter, T)
    end

    # Apply class exceptions before groups, and user values before model defaults.
    assigned = falses(length(labels))
    defaults = grouped ? provider.values : (;)
    for (groups, authored) in ((overrides, false), (defaults, true))
        for (key, value) in pairs(groups)
            members = _group_members(layout, provider, key)
            if authored
                provider isa ByComponent && members === () && continue
                !(provider isa ByComponent) &&
                    isnothing(members) &&
                    has_default_pft(components, plankton_defaults, key) &&
                    continue
            end
            entries = _parameter_entries(
                name, labels, key, something(members, ()); group_only=authored
            )
            _group_value(value) &&
            !(value isa AllometricParam && key in labels && !authored) || throw(
                ArgumentError(
                    "expected a finite number for :$name.$key or a law for a group"
                ),
            )
            indices = Tuple(
                i for (i, label) in enumerate(labels) if !assigned[i] &&
                    label in entries &&
                    (label == key || !hasproperty(overrides, label))
            )
            _resolve_entries!(result, assigned, laws, parameter, key, value, indices)
        end
    end
    if grouped
        indices = Tuple(i for i in eachindex(labels) if !assigned[i])
        _resolve_entries!(
            result, assigned, laws, parameter, nothing, provider.fallback, indices
        )
    end
    sort!(laws; by=law -> first(law.indices))
    return result, Tuple(laws)
end

function materialize_parameter_inputs(
    plan, layout, overrides, components, plankton_defaults
)
    T = layout.scalar_type
    inputs = Pair{Symbol,Any}[]
    laws = Pair{Symbol,Any}[]
    for (name, parameter) in pairs(plan.parameters)
        provider = parameter.definition.default
        override = get(overrides, name, nothing)
        if override isa AbstractParamDef
            provider = _default_provider(override)
            override = nothing
        elseif !isnothing(override) && !(override isa NamedTuple)
            push!(inputs, name => materialize_parameter_value(parameter, override, T))
            continue
        end

        if provider isa Union{NoDefault,DerivedDefault}
            isnothing(override) || throw(
                ArgumentError(
                    "parameter :$name has no direct default for partial overrides."
                ),
            )
            continue
        elseif !(provider isa GroupedDefault) && isnothing(override)
            value = materialize_parameter_default(provider, parameter, T)
        else
            value, active_laws = _vector_input(
                parameter,
                layout,
                provider,
                something(override, (;)),
                components,
                plankton_defaults,
            )
            isempty(active_laws) || push!(laws, name => active_laws)
        end
        push!(inputs, name => value)
    end
    return (; inputs...), (; laws...)
end

# A dependency tuple is fixed during preparation, rather than discovered inside AD.
function _derived_evaluator(kernel, ::Val{Deps}) where {Deps}
    return inputs -> kernel(NamedTuple{Deps}(inputs))
end

function _prepare_derived_defaults(plan, layout, inputs; derivation_owner)
    names = Tuple(
        name for (name, parameter) in pairs(plan.parameters) if
        parameter.definition.default isa DerivedDefault && !hasproperty(inputs, name)
    )
    return NamedTuple{names}(
        map(names) do name
            parameter = planned_parameter(plan, name)
            provider = parameter.definition.default
            dependencies = provider.deps
            missing_deps = Tuple(dep for dep in dependencies if !hasproperty(inputs, dep))
            isempty(missing_deps) || throw(
                ArgumentError(
                    "derived default :$name is missing dependencies: " *
                    join(string.(missing_deps), ", "),
                ),
            )
            metadata = (;
                name=parameter.name,
                storage_shape=parameter.storage_shape,
                storage_labels=parameter.storage_labels,
                dependency_labels=NamedTuple{dependencies}(
                    map(dep -> planned_parameter(plan, dep).storage_labels, dependencies)
                ),
            )
            # Preserve the metadata signature of external prepare_default methods.
            if provider.deriver isa InteractionMatrix
                axes = map(dep -> planned_parameter(plan, dep).axes, dependencies)
                metadata = (;
                    metadata...,
                    parameter.axes,
                    dependency_axes=NamedTuple{dependencies}(axes),
                )
            end
            kernel = prepare_default(provider.deriver, derivation_owner, layout, metadata)
            return _derived_evaluator(kernel, Val(dependencies))
        end,
    )
end

@inline function _evaluate_derived_defaults(inputs, derivations)
    return merge(inputs, map(evaluate -> evaluate(inputs), derivations))
end

function _checked_parameter_values(
    plan, ::Type{T}, bindings, resolved, derivations, constraints
) where {T<:Real}
    required = keys(plan.parameters)
    missing_names = Tuple(name for name in required if !hasproperty(resolved, name))
    isempty(missing_names) || throw(
        ArgumentError("missing required parameters: $(join(string.(missing_names), ", "))"),
    )
    ordered = NamedTuple{required}(resolved)
    reject_missing_parameter_values(ordered)
    validate_parameter_storage(plan, ordered, T; derived=keys(derivations))
    # A selected parameter can be constrained by a fixed value outside the update.
    validate_realized_parameters(bindings, resolved, constraints)
    return ordered
end

# Only materialize construction inputs used by at least one live derivation.
# Override keys are checked against the full plan before pruning.
function _live_parameter_plan(plan, overrides)
    any(
        name -> planned_parameter(plan, name).definition.default isa DerivedDefault,
        keys(overrides),
    ) || return plan
    dependencies = Set{Symbol}()
    for (name, parameter) in pairs(plan.parameters)
        default = parameter.definition.default
        if default isa DerivedDefault && !hasproperty(overrides, name)
            union!(dependencies, default.deps)
        end
    end
    names = Tuple(
        name for (name, parameter) in pairs(plan.parameters) if
        parameter.runtime_bound || name in dependencies
    )
    return ParameterPlan(NamedTuple{names}(plan.parameters))
end

"""Prepare ordinary parameter realization, retaining the numerical derivations and override provenance."""
function _prepare_parameter_realization(
    canonical, layout, plan, overrides; derivation_owner, plankton_defaults
)
    T = layout.scalar_type
    validate_override_keys(plan, overrides)
    plan = _live_parameter_plan(plan, overrides)
    inputs, laws = materialize_parameter_inputs(
        plan, layout, overrides, canonical.components, plankton_defaults
    )
    derivations = _prepare_derived_defaults(plan, layout, inputs; derivation_owner)
    constraints = parameter_constraints(canonical, layout, plan)
    resolved = _evaluate_derived_defaults(inputs, derivations)
    # Each domain applies to the entire parameter. Keep the first binding for errors.
    bindings = Tuple(unique(b -> (b.parameter, b.domain), canonical.parameter_bindings))
    values = _checked_parameter_values(
        plan, T, bindings, resolved, derivations, constraints
    )
    return (;
        scalar_type=T,
        layout,
        derivation_owner,
        bindings,
        plan,
        constraints,
        values,
        derivations,
        laws,
        explicit_override_keys=keys(overrides),
    )
end

# Host-only provenance for selecting independent inputs after construction.
# Keep the inputs of live derivations on the host, including any runtime
# dependencies. Their values can then be checked without reading device arrays.
function _parameter_input_metadata(prepared, arch)
    plan = prepared.plan
    outputs = NamedTuple{keys(prepared.derivations)}(plan.parameters)
    names = Tuple(
        name for (name, p) in pairs(plan.parameters) if
        !p.runtime_bound || any(output -> name in output.definition.default.deps, outputs)
    )
    input_values = NamedTuple{names}(prepared.values)
    input_axes = map(NamedTuple{names}(plan.parameters)) do input
        return (; input.axes, input.storage_labels, input.runtime_bound)
    end
    # Built-in derivations use labelled axes and diameters. External providers
    # can also use the owner and the full layout passed to prepare_default.
    external = any(outputs) do output
        deriver = output.definition.default.deriver
        return !(
            deriver isa AllometricPalatability ||
            deriver isa BroadcastConsumerAcrossResources
        )
    end
    layout = prepared.layout
    context = if external
        # Enzyme cannot shadow the type-valued scalar_type field of ModelLayout.
        fields = map(name -> getproperty(layout, name), propertynames(layout))
        (prepared.derivation_owner, fields)
    else
        (; layout.size_classes, layout.size_class_diameters)
    end
    # Equal class labels and initial values can mask different group memberships.
    component_groups = (;
        (
            name => layout.component_entities for
            (name, p) in pairs(plan.parameters) if p.definition.default isa ByComponent
        )...,
    )
    baseline = (;
        prepared.scalar_type,
        context,
        outputs,
        input_axes,
        input_values,
        prepared.laws,
        component_groups,
    )
    return (; plan, prepared.bindings, prepared.derivations, baseline, cpu=arch isa CPU)
end

_copy_parameter_value(x) = x isa AbstractArray ? copy(x) : x

# Retain only the affected numerical derivations. The public preparation path
# has already validated the selected inputs and discovered the active outputs.
function _prepare_parameter_realization(prepared, targets::Tuple, active)
    derivations = NamedTuple{targets}(prepared.derivations)
    # Explicit output overrides were excluded at preparation. Other derived
    # outputs retain their baseline values, even when inputs are updated repeatedly.
    realization = (; baseline=map(_copy_parameter_value, prepared.values), derivations)
    baseline = NamedTuple{keys(active.map)}(prepared.values)
    runtime_map = map(_parameter_selection, active.map, baseline)
    return (; realization, runtime_map)
end

function _validate_parameter_input(value, name)
    entries = value isa Real ? (value,) : value
    entries isa Union{Tuple,NamedTuple,AbstractArray} &&
        all(v -> v isa Real && !(v isa Bool) && isfinite(v), entries) &&
        return nothing
    return throw(ArgumentError("parameter input :$name must contain finite real values"))
end

# Each selected field occupies a contiguous slice of the flat vector. Prepare
# linear indices once so array reads and writes preserve the requested order.
_parameter_selection(index::Int, baseline) = index

function _parameter_selection(slots::Tuple, baseline)
    linear = LinearIndices(baseline)
    indices = Int[linear[slot.indices...] for slot in slots]
    positions =
        isempty(slots) ? (1:0) : (first(slots).active_index:last(slots).active_index)
    return (; indices, positions)
end

# Use the same element-wise writes as input updates on native arrays. Bulk
# slice copies here can corrupt Enzyme gradients after a GC during time stepping.
@inline function _gather_parameter!(p, value, index::Int)
    _replace_entries!(p, index:index, fill(value, 1))
    return nothing
end

@inline function _gather_parameter!(p, value, selection::NamedTuple)
    _replace_entries!(p, selection.positions, value[selection.indices])
    return nothing
end

# Dispatch separately for each output's scalar or array storage.
@inline _gather_parameters!(p, ::Tuple{}, ::Tuple{}) = nothing
@inline function _gather_parameters!(p, parameters::Tuple, selections::Tuple)
    _gather_parameter!(p, first(parameters), first(selections))
    return _gather_parameters!(p, Base.tail(parameters), Base.tail(selections))
end

@inline function _gather_runtime_vector!(
    p, resolved, gather::NamedTuple{Names}
) where {Names}
    selected = NamedTuple{Names}(resolved)
    _gather_parameters!(p, values(selected), values(gather))
    return p
end
