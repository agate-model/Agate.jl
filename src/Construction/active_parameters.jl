using ..Library.Allometry: PowerLaw, _cell_volume, _power_law, cast_paramdef
import ..Runtime: active_parameters, _realize_parameters
using ..Runtime: ActiveParameterSet, _direct_active_parameters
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

@inline _update_parameter_value(input_values, baseline, index::Int) = input_values[index]
@inline _update_parameter_value(input_values, baseline, indices::Tuple) =
    [index == 0 ? baseline[i] : input_values[index] for (i, index) in enumerate(indices)]
@inline _update_parameter_value(input_values, baseline, indices::AbstractMatrix) =
    map((base, index) -> index == 0 ? base : input_values[index], baseline, indices)

struct AllometricCoefficientMap{Indices,Kernel}
    indices::Indices
    evaluate::Kernel
    ninputs::Int
end

# Keep the scalar callable interface for custom laws.
function _prepare_allometry(law, diameters, indices)
    T = eltype(diameters)
    return function (inputs)
        eltype(inputs) === T ||
            throw(ArgumentError("expected coefficient inputs of type $T"))
        coeffs = merge(law.coeffs, _update_parameter_values(inputs, law.coeffs, indices))
        return T[law.model(coeffs, d) for d in diameters]
    end
end

# Fixed diameters let us evaluate all selected classes in one broadcast.
function _prepare_allometry(law::AllometricParam{PowerLaw}, diameters, indices)
    volumes = _cell_volume.(collect(diameters))
    defaults = law.coeffs
    return function (inputs)
        eltype(inputs) === eltype(volumes) ||
            throw(ArgumentError("expected coefficient inputs of type $(eltype(volumes))"))
        coeffs = merge(defaults, map(i -> view(inputs, i:i), indices))
        return _power_law(coeffs.prefactor, coeffs.exponent, volumes)
    end
end

@inline function _update_parameter_value(
    input_values, baseline, coefficient_map::AllometricCoefficientMap
)
    output = copy(baseline)
    for (i, value) in zip(coefficient_map.indices, coefficient_map.evaluate(input_values))
        output[i] = value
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

@inline function (parameter_map::ParameterMap{T})(input_values::AbstractVector{T}) where {T}
    _check_input_length(parameter_map, input_values)
    resolved = _realize_parameter_values(parameter_map, input_values)
    return _gather_runtime_vector(
        T, resolved, parameter_map.runtime_map, parameter_map.nruntime_parameters
    )
end

function _allometric_coefficient_map!(
    input_values, labels, prepared, parameter, selection; applicable
)
    name = parameter.name
    law_metadata = get(prepared.laws, name, nothing)
    !isnothing(law_metadata) && law_metadata.value.coeffs isa NamedTuple ||
        throw(ArgumentError("parameter :$name has no active allometric law"))
    law = law_metadata.value
    T = eltype(input_values)
    indices = law_metadata.indices
    if !isnothing(applicable)
        storage = only(parameter.storage_labels)
        indices = filter(i -> storage[i] in applicable, indices)
    end
    isempty(indices) && throw(
        ArgumentError("parameter :$name has no applicable SizeClasses governed by the law"),
    )
    diameters = map(i -> T(law_metadata.diameters[i]), indices)
    isempty(selection) && throw(ArgumentError("select at least one coefficient of :$name"))
    coefficient_indices = map(keys(selection), values(selection)) do coefficient, selected
        hasproperty(law.coeffs, coefficient) && selected === true ||
            throw(ArgumentError("select a coefficient of :$name with $coefficient=true"))
        value = getproperty(law.coeffs, coefficient)
        value isa Real || throw(ArgumentError("coefficient :$coefficient must be scalar"))
        _validate_parameter_input(value, name)
        return _push_active_value!(labels, input_values, "$name.$coefficient", value)
    end
    positions = NamedTuple{keys(selection)}(coefficient_indices)
    evaluate = _prepare_allometry(cast_paramdef(T, law), diameters, positions)
    return AllometricCoefficientMap(indices, evaluate, length(positions))
end

# Only construction-only inputs need dependency-specific applicability; runtime
# parameters already have process-derived storage axes.
function _construction_input_applicability(prepared, parameter, derived_outputs)
    outputs = Tuple(
        output for
        output in values(prepared.plan.parameters) if output.name in derived_outputs &&
            output.runtime_bound &&
            parameter.name in output.definition.default.deps
    )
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
    for output in outputs
        dimension = findfirst(==(axis), output.axes)
        isnothing(dimension) && return labels
        union!(applicable, output.storage_labels[dimension])
    end
    return Tuple(label for label in labels if label in applicable)
end

_input_update_indices(index::Int, baseline) = index

function _input_update_indices(slots::Tuple, baseline)
    indices = zeros(Int, size(baseline))
    for slot in slots
        indices[slot.indices...] = slot.active_index
    end
    return baseline isa AbstractVector ? Tuple(indices) : indices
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
        applicable = if parameter.runtime_bound
            nothing
        else
            _construction_input_applicability(prepared, parameter, derived_outputs)
        end
        if selector isa NamedTuple
            update = _allometric_coefficient_map!(
                input_values, labels, prepared, parameter, selector; applicable
            )
            return (; update, indices=map(i -> (i,), update.indices))
        end
        metadata = _parameter_metadata(bgc, name)
        indices = _parameter_indices(name, metadata, selector; applicable)
        isempty(indices) && throw(ArgumentError("select at least one entry of :$name"))
        slots = _active_parameter_entry!(
            labels, input_values, name, baseline, metadata, indices
        )
        return (; update=_input_update_indices(slots, baseline), indices)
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
    runtime_parameters = _runtime_parameter_set(bgc, runtime_indices)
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
    validation = (;
        prepared.plan, prepared.scalar_type, prepared.bindings, prepared.constraints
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

# Direct runtime selections use the identity map. Only coefficients and
# inputs to live derivations require a prepared parameter map.
function active_parameters(bgc::AgateBGC; kwargs...)
    selection = (; kwargs...)
    parameter_metadata =
        isnothing(bgc.metadata) ? nothing : get(bgc.metadata, :parameter_inputs, nothing)
    requires_parameter_map = any(keys(selection)) do name
        metadata = _parameter_metadata(bgc, name)
        derived =
            !isnothing(parameter_metadata) && any(
                target -> hasproperty(parameter_metadata.derivations, target),
                metadata.derived_runtime_parameters,
            )
        return !metadata.runtime_bound ||
               getproperty(selection, name) isa NamedTuple ||
               derived
    end
    requires_parameter_map || return _direct_active_parameters(bgc, selection)
    !isnothing(parameter_metadata) ||
        throw(ArgumentError("select parameter inputs on the original constructed model"))
    parameter_metadata.cpu ||
        throw(ArgumentError("parameter input selection requires a CPU model"))
    resolved = NamedTuple{keys(parameter_metadata.plan.parameters)}(
        merge(parameter_metadata.construction_values, bgc.parameters)
    )
    prepared = merge(
        parameter_metadata,
        (; values=resolved, constraints=bgc.metadata.parameter_constraints),
    )
    return _mapped_active_parameters(bgc, prepared, selection)
end

function _realize_parameters(::AllometricCoefficientMap, active, input_values)
    return _realize_parameters(active.validation.parameter_map, active, input_values)
end

function _realize_parameters(parameter_map::ParameterMap, active, input_values)
    validation = active.validation
    T = validation.scalar_type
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
    runtime_values = _gather_runtime_vector(
        T, checked, parameter_map.runtime_map, parameter_map.nruntime_parameters
    )
    all(isfinite, runtime_values) ||
        throw(ArgumentError("realized runtime parameter vector must be finite"))
    return runtime_values
end
