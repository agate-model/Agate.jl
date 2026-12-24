using ..Library.Allometry: cast_paramdef
using ..Parameters: _parameter_scalar_type
using ..Processes: ParameterPlan, constraint_is_active
import ..Runtime: active_parameters, _realize_parameters
using ..Runtime: ActiveParameterSet, Shared, _direct_active_parameters
using ..Runtime:
    _parameter_metadata,
    _parameter_indices,
    _push_active_value!,
    _active_parameter_entry!,
    _runtime_parameter_set

# The numerical map retains only the fixed numeric baseline, derivations and
# index maps. Structural validation and compilation happen on the host.
struct ParameterMap{T,Realization,InputMap,RuntimeMap}
    realization::Realization
    input_map::InputMap
    runtime_map::RuntimeMap
    ninputs::Int
    nruntime_parameters::Int
end

# A zero-dimensional view avoids copying a slice or indexing a device vector directly.
@inline _update_parameter_value(input_values, baseline, index::Int) =
    reshape(view(input_values, index:index), ())[]

# Keep native Enzyme's element-wise update on dense Julia arrays. Traced
# arrays implement the same indexed assignment as a single array operation.
@inline function _replace_entries!(output::Array, indices, values)
    for (i, value) in zip(indices, values)
        output[i] = value
    end
    return output
end

@inline _replace_entries!(output, indices, values) = Base.setindex!(output, values, indices)

@inline function _copy_baseline(baseline, input_values)
    T = eltype(input_values)
    return eltype(baseline) === T ? copy(baseline) : T.(baseline)
end

@inline function _update_parameter_value(input_values, baseline, selection::NamedTuple)
    return _replace_entries!(
        _copy_baseline(baseline, input_values),
        selection.indices,
        input_values[selection.positions],
    )
end

struct AllometricCoefficientMap{Indices,Kernel}
    indices::Indices
    evaluate::Kernel
    ninputs::Int
end

# Broadcast one-element views of the selected coefficients over the diameters.
# Each law still receives a named tuple of scalar coefficients and one diameter.
function _prepare_allometry(law, diameters, positions)
    return function (inputs)
        T = _parameter_scalar_type(eltype(diameters), eltype(inputs))
        eltype(inputs) === T ||
            throw(ArgumentError("expected coefficient inputs of type $T"))
        coefficients = T === eltype(diameters) ? law.coeffs : cast_paramdef(T, law).coeffs
        selected = map(i -> view(inputs, i:i), positions)
        return broadcast(diameters, values(selected)...) do diameter, values...
            coeffs = merge(coefficients, NamedTuple{keys(positions)}(values))
            return convert(T, law.model(coeffs, convert(T, diameter)))
        end
    end
end

@inline function _update_parameter_value(
    input_values, baseline, coefficient_map::AllometricCoefficientMap
)
    return _update_parameter_value(input_values, baseline, (coefficient_map,))
end

@inline function _update_parameter_value(input_values, baseline, laws::Tuple)
    output = _copy_baseline(baseline, input_values)
    foreach(laws) do law
        _replace_entries!(output, law.indices, law.evaluate(input_values))
    end
    return output
end

@inline function _update_parameter_values(
    input_values, baseline, input_map::NamedTuple{Names}
) where {Names}
    # Select the fixed fields before mapping over values. A runtime Symbol
    # lookup on a mixed scalar/array NamedTuple introduces boxed unions in AD.
    selected = NamedTuple{Names}(baseline)
    return NamedTuple{Names}(
        map(
            (base, indices) -> _update_parameter_value(input_values, base, indices),
            values(selected),
            values(input_map),
        ),
    )
end

@inline function _realize_parameter_values(parameter_map::ParameterMap, input_values)
    updates = _update_parameter_values(
        input_values, parameter_map.realization.baseline, parameter_map.input_map
    )
    inputs = merge(parameter_map.realization.baseline, updates)
    return _evaluate_derived_defaults(inputs, parameter_map.realization.derivations)
end

@inline function _check_input_length(parameter_map, input_values)
    length(input_values) == parameter_map.ninputs || throw(
        DimensionMismatch(
            "expected $(parameter_map.ninputs) parameter input values; got $(length(input_values))",
        ),
    )
    Base.require_one_based_indexing(input_values)
end

@inline function (parameter_map::AllometricCoefficientMap)(input_values::AbstractVector)
    _check_input_length(parameter_map, input_values)
    return parameter_map.evaluate(input_values)
end

@inline function (parameter_map::ParameterMap{T})(input_values::AbstractVector) where {T}
    _check_input_length(parameter_map, input_values)
    S = _parameter_scalar_type(T, eltype(input_values))
    p = similar(input_values, S, parameter_map.nruntime_parameters)
    eltype(input_values) === eltype(p) ||
        throw(ArgumentError("expected parameter inputs of type $T"))
    resolved = _realize_parameter_values(parameter_map, input_values)
    return _gather_runtime_vector!(p, resolved, parameter_map.runtime_map)
end

function _allometric_input!(
    input_values, labels, prepared, parameter, selection; applicable
)
    name = parameter.name
    laws = get(prepared.laws, name, ())
    isempty(selection) && throw(ArgumentError("select at least one coefficient of :$name"))
    # Flat keys select the fallback. Nested keys identify a named group law.
    # Preserve user input order even when fallback and group keys are interleaved.
    slots = [Pair{Symbol,Int}[] for _ in laws]
    for (key, selected) in pairs(selection)
        group = selected isa NamedTuple ? key : nothing
        prefix = isnothing(group) ? string(name) : "$name.$group"
        i = findfirst(law -> law.group === group, laws)
        isnothing(i) && throw(ArgumentError("no active allometric law for $prefix"))
        coeffs = laws[i].value.coeffs
        entries = isnothing(group) ? (key => selected,) : pairs(selected)
        isempty(entries) &&
            throw(ArgumentError("select at least one coefficient of $prefix"))
        for (coefficient, flag) in entries
            coeffs isa NamedTuple && hasproperty(coeffs, coefficient) && flag === true ||
                throw(
                    ArgumentError("select a coefficient of $prefix with $coefficient=true")
                )
            value = getproperty(coeffs, coefficient)
            value isa Real ||
                throw(ArgumentError("coefficient :$coefficient must be scalar"))
            _validate_parameter_input(value, name)
            slot = _push_active_value!(labels, input_values, "$prefix.$coefficient", value)
            push!(slots[i], coefficient => slot)
        end
    end

    T = eltype(input_values)
    storage = only(parameter.storage_labels)
    maps = AllometricCoefficientMap[]
    for (law, coefficients) in zip(laws, slots)
        isempty(coefficients) && continue
        indices = Int[
            i for i in law.indices if isnothing(applicable) || storage[i] in applicable
        ]
        isempty(indices) && throw(ArgumentError("no applicable SizeClasses for :$name"))
        diameters = T[parameter.storage_diameters[i] for i in indices]
        evaluate = _prepare_allometry(
            cast_paramdef(T, law.value), diameters, (; coefficients...)
        )
        push!(maps, AllometricCoefficientMap(indices, evaluate, length(coefficients)))
    end
    if length(maps) == 1
        update = only(maps)
        indices = update.indices
    else
        update = Tuple(maps)
        indices = sort!([i for m in maps for i in m.indices])
    end
    return (; update, indices=Tuple((i,) for i in indices))
end

# Only construction-only inputs need dependency-specific applicability; runtime
# parameters already have process-derived storage axes.
function _construction_input_applicability(plan, parameter, metadata)
    parameter.runtime_bound && return nothing
    outputs = metadata.derived_runtime_parameters
    isempty(outputs) && throw(
        ArgumentError(
            "construction input :$(parameter.name) has no live derived runtime output (check explicit output overrides)",
        ),
    )
    parameter.naxes == 1 || return nothing
    labels = only(parameter.storage_labels)
    axis = only(parameter.axes)
    axis === :plankton && return labels
    applicable = Set{Symbol}()
    for name in outputs
        output = planned_parameter(plan, name)
        dimension = findfirst(==(axis), output.axes)
        isnothing(dimension) && return labels
        union!(applicable, output.storage_labels[dimension])
    end
    return Tuple(label for label in labels if label in applicable)
end

function _shared_input!(
    input_values, labels, name, metadata, applicable, selector, baseline, groups
)
    metadata.naxes == 1 ||
        throw(ArgumentError("Shared requires a vector parameter, got :$name"))
    axis = isnothing(applicable) ? only(metadata.labels) : applicable
    entries = Symbol[
        entry for key in selector.entries for
        entry in _parameter_entries(name, axis, key, get(groups, key, ()))
    ]
    isempty(entries) && throw(ArgumentError("select at least one entry of :$name"))
    indices = _parameter_indices(name, metadata, Tuple(entries); applicable)
    positions = [only(i) for i in indices]
    value = baseline[first(positions)]
    all(i -> baseline[i] == value, positions) ||
        throw(ArgumentError("shared entries of :$name must have equal initial values"))
    label = "$name[$(join(selector.entries, ", "))]"
    slot = _push_active_value!(labels, input_values, label, value)
    update = (; indices=positions, positions=fill(slot, length(positions)))
    return (; update, indices)
end

function _prepare_input_map(bgc, prepared, selection, derived_outputs)
    T = prepared.scalar_type
    T <: AbstractFloat ||
        throw(ArgumentError("parameter realization requires floating-point parameters"))
    isempty(selection) && throw(ArgumentError("select at least one parameter input"))
    input_values = T[]
    labels = String[]
    names = keys(selection)
    selected = map(names, values(selection)) do name, selector
        parameter = planned_parameter(prepared.plan, name)
        name in derived_outputs && throw(
            ArgumentError(
                "parameter :$name depends on a selected parameter input; select one representation",
            ),
        )
        baseline = getproperty(prepared.values, name)
        _validate_parameter_input(baseline, name)
        metadata = _parameter_metadata(bgc, name)
        applicable = _construction_input_applicability(prepared.plan, parameter, metadata)
        if selector isa Shared
            return _shared_input!(
                input_values,
                labels,
                name,
                metadata,
                applicable,
                selector,
                baseline,
                get(prepared.component_groups, name, bgc.metadata.pft_entities),
            )
        elseif selector isa NamedTuple
            return _allometric_input!(
                input_values, labels, prepared, parameter, selector; applicable
            )
        end
        indices = _parameter_indices(name, metadata, selector; applicable)
        isempty(indices) && throw(ArgumentError("select at least one entry of :$name"))
        slots = _active_parameter_entry!(
            labels, input_values, name, baseline, metadata, indices
        )
        return (; update=_parameter_selection(slots, baseline), indices)
    end
    input_map = NamedTuple{names}(map(entry -> entry.update, selected))
    indices = NamedTuple{names}(map(entry -> entry.indices, selected))
    return input_map, indices, input_values, Tuple(labels)
end

function _mapped_runtime_indices(bgc, prepared, indices, derived_outputs)
    targets = Tuple(
        name for (name, parameter) in pairs(prepared.plan.parameters) if
        parameter.runtime_bound && (hasproperty(indices, name) || name in derived_outputs)
    )
    return NamedTuple{targets}(
        map(targets) do name
            hasproperty(indices, name) && return getproperty(indices, name)
            metadata = _parameter_metadata(bgc, name)
            if metadata.naxes == 0 &&
                typeof(getproperty(prepared.values, name)) !== prepared.scalar_type
                throw(
                    ArgumentError(
                        "derived runtime parameter :$name must be a continuous numeric value",
                    ),
                )
            end
            return _parameter_indices(name, metadata, true)
        end,
    )
end

function _mapped_active_parameters(bgc, prepared, selection)
    derived_outputs = Tuple(
        name for name in keys(prepared.derivations) if any(
            dep -> hasproperty(selection, dep),
            planned_parameter(prepared.plan, name).definition.default.deps,
        )
    )
    input_map, indices, input_values, labels = _prepare_input_map(
        bgc, prepared, selection, derived_outputs
    )
    runtime_indices = _mapped_runtime_indices(bgc, prepared, indices, derived_outputs)
    runtime_parameters = _runtime_parameter_set(bgc, runtime_indices, prepared.baseline)
    prepared_map = _prepare_parameter_realization(
        prepared, derived_outputs, runtime_parameters
    )
    T = prepared.scalar_type
    parameter_map = ParameterMap{
        T,
        typeof(prepared_map.realization),
        typeof(input_map),
        typeof(prepared_map.runtime_map),
    }(
        prepared_map.realization,
        input_map,
        prepared_map.runtime_map,
        length(input_values),
        length(runtime_parameters),
    )
    # Recheck each changed input and every entry of each recomputed output.
    names = (keys(input_map)..., derived_outputs...)
    validation = (;
        plan=ParameterPlan(NamedTuple{names}(prepared.plan.parameters)),
        prepared.scalar_type,
        bindings=filter(binding -> binding.parameter in names, prepared.bindings),
        constraints=filter(
            c -> constraint_is_active(c, runtime_parameters.map), prepared.constraints
        ),
    )
    # A single law emits its unfixed entries in runtime order. Only host
    # validation needs to restore the other entries and check coupled constraints.
    if isempty(derived_outputs) &&
        length(input_map) == 1 &&
        only(input_map) isa AllometricCoefficientMap
        validation = merge(validation, (; parameter_map))
        law = only(input_map)
        parameter_map = AllometricCoefficientMap(nothing, law.evaluate, law.ninputs)
    end
    return ActiveParameterSet(
        runtime_parameters, input_values, labels, parameter_map, validation
    )
end

# Independent runtime entries use the identity map. Shared entries, coefficients
# and inputs to live derivations require a prepared parameter map.
function active_parameters(bgc; kwargs...)
    selection = (; kwargs...)
    requires_parameter_map = any(keys(selection)) do name
        metadata = _parameter_metadata(bgc, name)
        return !metadata.runtime_bound ||
               getproperty(selection, name) isa Union{Shared,NamedTuple} ||
               !isempty(metadata.derived_runtime_parameters)
    end
    requires_parameter_map || return _direct_active_parameters(bgc, selection)

    parameter_metadata = get(bgc.metadata, :parameter_inputs, nothing)
    !isnothing(parameter_metadata) ||
        throw(ArgumentError("select parameter inputs on the original constructed model"))
    parameter_metadata.cpu ||
        throw(ArgumentError("parameter input selection requires a CPU model"))
    resolved = NamedTuple{keys(parameter_metadata.plan.parameters)}(
        merge(parameter_metadata.baseline.input_values, bgc.parameters)
    )
    prepared = merge(
        parameter_metadata,
        parameter_metadata.baseline,
        (; values=resolved, constraints=bgc.metadata.parameter_constraints),
    )
    return _mapped_active_parameters(bgc, prepared, selection)
end

function _realize_parameters(::AllometricCoefficientMap, active, input_values)
    return _realize_parameters(active.validation.parameter_map, active, input_values)
end

function _realize_parameters(parameter_map::ParameterMap, active, input_values)
    validation = active.validation
    T = _parameter_scalar_type(validation.scalar_type, eltype(input_values))
    length(input_values) == length(active.values) &&
    eltype(input_values) === T &&
    all(isfinite, input_values) || throw(
        ArgumentError(
            "expected $(length(active.values)) finite parameter input values with eltype $T",
        ),
    )
    Base.require_one_based_indexing(input_values)
    resolved = _realize_parameter_values(parameter_map, input_values)
    checked = _checked_parameter_values(
        validation.plan,
        T,
        validation.bindings,
        resolved,
        parameter_map.realization.derivations,
        validation.constraints,
    )
    runtime_values = Vector{T}(undef, parameter_map.nruntime_parameters)
    _gather_runtime_vector!(runtime_values, checked, parameter_map.runtime_map)
    all(isfinite, runtime_values) ||
        throw(ArgumentError("realized runtime parameter vector must be finite"))
    return runtime_values
end
