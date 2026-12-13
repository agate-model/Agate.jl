using ..Library.Allometry: cast_paramdef
import ..Runtime: active_parameters, realize_parameters, validate_active_parameters
using ..Runtime: _runtime_active_parameters
using ..Runtime:
    _parameter_metadata,
    _parameter_indices,
    _push_active_value!,
    _active_parameter_entry!,
    _active_parameter_set

# The numerical map retains only the fixed numeric baseline, derivations and
# index maps. Structural validation and compilation happen on the host.
struct ScientificParameterMap{T,Realization,InputMap,RuntimeMap}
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

struct AllometricCoefficientMap{Law,Indices,Diameters,Coefficients}
    law::Law
    indices::Indices
    diameters::Diameters
    coefficient_indices::Coefficients
end

@inline function _update_parameter_value(
    input_values, baseline, coefficient_map::AllometricCoefficientMap
)
    law = coefficient_map.law
    coeffs = merge(
        law.coeffs,
        _update_parameter_values(
            input_values, law.coeffs, coefficient_map.coefficient_indices
        ),
    )
    output = copy(baseline)
    for (i, diameter) in zip(coefficient_map.indices, coefficient_map.diameters)
        output[i] = law.model(coeffs, diameter)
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

@inline function _realize_parameter_values(
    parameter_map::ScientificParameterMap, input_values
)
    updates = _update_parameter_values(
        input_values, parameter_map.realization.baseline, parameter_map.input_map
    )
    inputs = merge(parameter_map.realization.baseline, updates)
    return _evaluate_derived_defaults(inputs, parameter_map.realization.derivations)
end

@inline function (parameter_map::ScientificParameterMap{T})(
    input_values::AbstractVector{T}
) where {T}
    length(input_values) == parameter_map.ninputs || throw(
        DimensionMismatch(
            "expected $(parameter_map.ninputs) scientific input values; got $(length(input_values))",
        ),
    )
    Base.require_one_based_indexing(input_values)
    resolved = _realize_parameter_values(parameter_map, input_values)
    return _gather_runtime_vector(
        T, resolved, parameter_map.runtime_map, parameter_map.nruntime_parameters
    )
end

"""Selected scientific inputs and their numerical runtime map.

`labels` and `values` describe the independent input vector. `runtime_parameters`
selects the corresponding flat numerical vector consumed by `parameterized` and
`ode_problem`; `parameter_map` maps the inputs to that vector.
"""
struct ActiveScientificParameterSet{Active,Values,Labels,Map,Validation}
    runtime_parameters::Active
    values::Values
    labels::Labels
    parameter_map::Map
    validation::Validation
end

Base.length(active::ActiveScientificParameterSet) = length(active.values)
Base.isempty(active::ActiveScientificParameterSet) = isempty(active.values)

function validate_active_parameters(bgc, p, active::ActiveScientificParameterSet)
    return throw(
        ArgumentError(
            "realize scientific inputs with realize_parameters and pass active.runtime_parameters",
        ),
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
        _validate_scientific_input(value, name)
        return _push_active_value!(labels, input_values, "$name.$coefficient", value)
    end
    return AllometricCoefficientMap(
        cast_paramdef(T, law),
        indices,
        diameters,
        NamedTuple{keys(selection)}(coefficient_indices),
    )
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
    parameter.rank == 1 || return nothing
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
    T <: AbstractFloat || throw(
        ArgumentError(
            "scientific parameter realization requires floating-point parameters"
        ),
    )
    isempty(selection) && throw(ArgumentError("select at least one scientific input"))
    input_values = T[]
    labels = String[]
    names = keys(selection)
    selected = map(names, values(selection)) do name, selector
        parameter = planned_parameter(prepared.plan, name)
        name in derived_outputs && throw(
            ArgumentError(
                "parameter :$name depends on a selected scientific input; select one representation",
            ),
        )
        baseline = getproperty(prepared.values, name)
        _validate_scientific_input(baseline, name)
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

function _scientific_runtime_indices(bgc, prepared, indices, derived_outputs)
    targets = Tuple(
        name for (name, parameter) in pairs(prepared.plan.parameters) if
        parameter.runtime_bound && (hasproperty(indices, name) || name in derived_outputs)
    )
    return NamedTuple{targets}(
        map(targets) do name
            hasproperty(indices, name) && return getproperty(indices, name)
            metadata = _parameter_metadata(bgc, name)
            if metadata.rank == 0 &&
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

function _active_scientific_parameters(bgc, prepared, selection)
    derived_outputs = Tuple(
        name for name in keys(prepared.derivations) if any(
            dep -> hasproperty(selection, dep),
            planned_parameter(prepared.plan, name).definition.default.deps,
        )
    )
    input_map, indices, input_values, labels = _prepare_input_map(
        bgc, prepared, selection, derived_outputs
    )
    runtime_indices = _scientific_runtime_indices(bgc, prepared, indices, derived_outputs)
    runtime_parameters = _active_parameter_set(bgc, runtime_indices)
    prepared_map = _prepare_scientific_realization(
        prepared, derived_outputs, runtime_parameters
    )
    T = prepared.scalar_type
    parameter_map = ScientificParameterMap{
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
    return ActiveScientificParameterSet(
        runtime_parameters, input_values, labels, parameter_map, validation
    )
end

# Direct numerical selection keeps the existing lightweight runtime set. Only
# coefficient or construction selections need the scientific realization map.
function active_parameters(bgc::AgateBGC; kwargs...)
    selection = (; kwargs...)
    scientific_metadata =
        isnothing(bgc.metadata) ? nothing : get(bgc.metadata, :scientific_inputs, nothing)
    requires_scientific_map = any(keys(selection)) do name
        metadata = _parameter_metadata(bgc, name)
        derived =
            !isnothing(scientific_metadata) && any(
                target -> hasproperty(scientific_metadata.derivations, target),
                metadata.derived_runtime_parameters,
            )
        return !metadata.runtime_bound ||
               getproperty(selection, name) isa NamedTuple ||
               derived
    end
    requires_scientific_map || return _runtime_active_parameters(bgc, selection)
    !isnothing(scientific_metadata) ||
        throw(ArgumentError("select scientific inputs on the original constructed model"))
    scientific_metadata.cpu ||
        throw(ArgumentError("scientific input selection requires a CPU model"))
    resolved = NamedTuple{keys(scientific_metadata.plan.parameters)}(
        merge(scientific_metadata.construction_values, bgc.parameters)
    )
    prepared = merge(
        scientific_metadata,
        (; values=resolved, constraints=bgc.metadata.parameter_constraints),
    )
    return _active_scientific_parameters(bgc, prepared, selection)
end

"""
    realize_parameters(active, input_values) -> runtime_values

Realize the dependent runtime vector in `active.runtime_parameters` order.
`input_values` must be a one-based vector of finite values with the same floating-point element
type and length as `active.values`. Pass `runtime_values` and `active.runtime_parameters` to
`parameterized` or `ode_problem` with the original constructed model. Each call checks
declared runtime parameter domains and coupled constraints, and leaves the baseline
unchanged. Model providers or optimization setups are responsible for biological
bounds on the scientific inputs.
"""
function realize_parameters(
    active::ActiveScientificParameterSet, input_values::AbstractVector
)
    validation = active.validation
    T = validation.scalar_type
    length(input_values) == length(active.values) &&
    eltype(input_values) === T &&
    all(isfinite, input_values) || throw(
        ArgumentError(
            "expected $(length(active.values)) finite scientific input values with eltype $T",
        ),
    )
    Base.require_one_based_indexing(input_values)
    parameter_map = active.parameter_map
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
