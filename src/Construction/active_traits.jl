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
struct TraitParameterMap{T,Numerics,Slots,Gather}
    numerics::Numerics
    slots::Slots
    gather::Gather
    ntraits::Int
    nruntime::Int
end

@inline _trait_update(tau, baseline, index::Int) = tau[index]
@inline _trait_update(tau, baseline, indices::Tuple) =
    [index == 0 ? baseline[i] : tau[index] for (i, index) in enumerate(indices)]
@inline _trait_update(tau, baseline, indices::AbstractMatrix) =
    map((base, index) -> index == 0 ? base : tau[index], baseline, indices)

struct AllometricTraitSlots{Law,Indices,Diameters,Coefficients}
    law::Law
    indices::Indices
    diameters::Diameters
    coefficients::Coefficients
end

@inline function _trait_update(tau, baseline, slots::AllometricTraitSlots)
    law = slots.law
    coeffs = merge(law.coeffs, _trait_updates(tau, law.coeffs, slots.coefficients))
    output = copy(baseline)
    for (i, diameter) in zip(slots.indices, slots.diameters)
        output[i] = law.model(coeffs, diameter)
    end
    return output
end

@inline function _trait_updates(tau, baseline, slots::NamedTuple{Names}) where {Names}
    # Select the fixed fields before mapping over values. A runtime Symbol
    # lookup on a mixed scalar/array NamedTuple introduces boxed unions in AD.
    selected = NamedTuple{Names}(baseline)
    return NamedTuple{Names}(
        map(
            (base, indices) -> _trait_update(tau, base, indices),
            values(selected),
            values(slots),
        ),
    )
end

@inline function _realized_trait_values(f::TraitParameterMap, tau)
    updates = _trait_updates(tau, f.numerics.baseline, f.slots)
    inputs = merge(f.numerics.baseline, updates)
    return _evaluate_derived_defaults(inputs, f.numerics.derivations)
end

@inline function (f::TraitParameterMap{T})(tau::AbstractVector{T}) where {T}
    length(tau) == f.ntraits ||
        throw(DimensionMismatch("expected $(f.ntraits) trait values; got $(length(tau))"))
    Base.require_one_based_indexing(tau)
    return _gather_runtime_vector(T, _realized_trait_values(f, tau), f.gather, f.nruntime)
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

function _allometric_trait_slots!(tau, labels, prepared, parameter, selection; applicable)
    name = parameter.name
    input = get(prepared.laws, name, nothing)
    !isnothing(input) && input.value.coeffs isa NamedTuple ||
        throw(ArgumentError("parameter :$name has no active allometric law"))
    law = input.value
    T = eltype(tau)
    indices = input.indices
    if !isnothing(applicable)
        storage = only(parameter.storage_labels)
        indices = filter(i -> storage[i] in applicable, indices)
    end
    isempty(indices) && throw(
        ArgumentError("parameter :$name has no applicable SizeClasses governed by the law"),
    )
    diameters = map(i -> T(input.diameters[i]), indices)
    isempty(selection) && throw(ArgumentError("select at least one coefficient of :$name"))
    coefficients = map(keys(selection), values(selection)) do coefficient, selected
        hasproperty(law.coeffs, coefficient) && selected === true ||
            throw(ArgumentError("select a coefficient of :$name with $coefficient=true"))
        value = getproperty(law.coeffs, coefficient)
        value isa Real || throw(ArgumentError("coefficient :$coefficient must be scalar"))
        _validate_trait_input(value, name)
        return _push_active_value!(labels, tau, "$name.$coefficient", value)
    end
    return AllometricTraitSlots(
        cast_paramdef(T, law), indices, diameters, NamedTuple{keys(selection)}(coefficients)
    )
end

# Only construction-only inputs need dependency-specific applicability; runtime
# parameters already have process-derived storage axes.
function _construction_trait_applicability(prepared, parameter, affected)
    outputs = Tuple(
        output for output in values(prepared.plan.parameters) if output.name in affected &&
            output.runtime_bound &&
            parameter.name in output.definition.default.deps
    )
    isempty(outputs) && throw(
        ArgumentError(
            "construction trait :$(parameter.name) has no live derived runtime output (check explicit output overrides)",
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

_trait_update_indices(index::Int, baseline) = index

function _trait_update_indices(slots::Tuple, baseline)
    indices = zeros(Int, size(baseline))
    for slot in slots
        indices[slot.indices...] = slot.active_index
    end
    return baseline isa AbstractVector ? Tuple(indices) : indices
end

function _trait_slots(bgc, prepared, selection, affected)
    T = prepared.scalar_type
    T <: AbstractFloat ||
        throw(ArgumentError("trait realization requires floating-point parameters"))
    isempty(selection) && throw(ArgumentError("select at least one scientific input"))
    tau = T[]
    labels = String[]
    names = keys(selection)
    selected = map(names, values(selection)) do name, selector
        parameter = planned_parameter(prepared.plan, name)
        name in affected && throw(
            ArgumentError(
                "parameter :$name depends on a selected scientific input; select one representation",
            ),
        )
        baseline = getproperty(prepared.values, name)
        _validate_trait_input(baseline, name)
        applicable = if parameter.runtime_bound
            nothing
        else
            _construction_trait_applicability(prepared, parameter, affected)
        end
        if selector isa NamedTuple
            update = _allometric_trait_slots!(
                tau, labels, prepared, parameter, selector; applicable
            )
            return (; update, indices=map(i -> (i,), update.indices))
        end
        metadata = _parameter_metadata(bgc, name)
        indices = _parameter_indices(name, metadata, selector; applicable)
        isempty(indices) && throw(ArgumentError("select at least one entry of :$name"))
        slots = _active_parameter_entry!(labels, tau, name, baseline, metadata, indices)
        return (; update=_trait_update_indices(slots, baseline), indices)
    end
    slots = NamedTuple{names}(map(entry -> entry.update, selected))
    indices = NamedTuple{names}(map(entry -> entry.indices, selected))
    return slots, indices, tau, Tuple(labels)
end

function _trait_runtime_indices(bgc, prepared, indices, affected)
    targets = Tuple(
        name for (name, parameter) in pairs(prepared.plan.parameters) if
        parameter.runtime_bound && (hasproperty(indices, name) || name in affected)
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
    affected = Tuple(
        name for name in keys(prepared.derivations) if any(
            dep -> hasproperty(selection, dep),
            planned_parameter(prepared.plan, name).definition.default.deps,
        )
    )
    slots, indices, tau, labels = _trait_slots(bgc, prepared, selection, affected)
    runtime_indices = _trait_runtime_indices(bgc, prepared, indices, affected)
    active = _active_parameter_set(bgc, runtime_indices)
    numerical = _prepare_trait_realization(prepared, affected, active)
    T = prepared.scalar_type
    f = TraitParameterMap{
        T,typeof(numerical.numerics),typeof(slots),typeof(numerical.gather)
    }(
        numerical.numerics, slots, numerical.gather, length(tau), length(active)
    )
    validation = (;
        prepared.plan, prepared.scalar_type, prepared.bindings, prepared.constraints
    )
    return ActiveScientificParameterSet(active, tau, labels, f, validation)
end

# Direct numerical selection keeps the existing lightweight runtime set. Only
# coefficient or construction selections need the scientific realization map.
function active_parameters(bgc::AgateBGC; kwargs...)
    selection = (; kwargs...)
    inputs =
        isnothing(bgc.metadata) ? nothing : get(bgc.metadata, :scientific_inputs, nothing)
    scientific = any(keys(selection)) do name
        metadata = _parameter_metadata(bgc, name)
        derived =
            !isnothing(inputs) && any(
                target -> hasproperty(inputs.derivations, target),
                metadata.derived_runtime_parameters,
            )
        return !metadata.runtime_bound ||
               getproperty(selection, name) isa NamedTuple ||
               derived
    end
    scientific || return _runtime_active_parameters(bgc, selection)
    !isnothing(inputs) ||
        throw(ArgumentError("select scientific inputs on the original constructed model"))
    inputs.cpu || throw(ArgumentError("scientific input selection requires a CPU model"))
    resolved = NamedTuple{keys(inputs.plan.parameters)}(
        merge(inputs.construction_values, bgc.parameters)
    )
    prepared = merge(
        inputs, (; values=resolved, constraints=bgc.metadata.parameter_constraints)
    )
    return _active_scientific_parameters(bgc, prepared, selection)
end

"""
    realize_parameters(active, theta) -> p

Realize the dependent runtime vector in `active.runtime_parameters` order.
`theta` must be a one-based vector of finite values with the same floating-point element
type and length as `active.values`. Pass `p` and `active.runtime_parameters` to
`parameterized` or `ode_problem` with the original constructed model. Each call checks
declared runtime parameter domains and coupled constraints, and leaves the baseline
unchanged. Model providers or optimization setups are responsible for biological bounds on the scientific inputs.
"""
function realize_parameters(active::ActiveScientificParameterSet, tau::AbstractVector)
    validation = active.validation
    T = validation.scalar_type
    length(tau) == length(active.values) && eltype(tau) === T && all(isfinite, tau) ||
        throw(
            ArgumentError(
                "expected $(length(active.values)) finite trait values with eltype $T"
            ),
        )
    Base.require_one_based_indexing(tau)
    f = active.parameter_map
    resolved = _realized_trait_values(f, tau)
    checked = _checked_parameter_values(
        validation.plan,
        T,
        validation.bindings,
        resolved,
        f.numerics.derivations,
        validation.constraints,
    )
    p = _gather_runtime_vector(T, checked, f.gather, f.nruntime)
    all(isfinite, p) ||
        throw(ArgumentError("realized runtime parameter vector must be finite"))
    return p
end
