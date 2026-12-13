using ..Library.Allometry: cast_paramdef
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

"""Selected continuous scientific inputs and their dependent runtime parameters.

Returned by [`active_traits`](@ref). `labels` and `values` describe the flat trait
vector; `active_parameters` describes the corresponding runtime parameter vector.
"""
struct ActiveTraitSet{BGC,Active,Values,Labels,Selection,Overrides,Map,Construction}
    bgc::BGC
    active_parameters::Active
    values::Values
    labels::Labels
    trait_selection::Selection
    explicit_override_keys::Overrides
    parameter_map::Map
    construction::Construction
end

function _allometric_trait_slots!(tau, labels, prepared, parameter, selection; applicable)
    name = parameter.name
    override = get(prepared.parameter_overrides, name, nothing)
    input = _diameter_indexed_input(parameter, override)
    law = input.value
    law isa AllometricParam && law.coeffs isa NamedTuple ||
        throw(ArgumentError("parameter :$name has no active allometric law"))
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
    T = prepared.layout.scalar_type
    T <: AbstractFloat ||
        throw(ArgumentError("trait realization requires floating-point parameters"))
    isempty(selection) && throw(ArgumentError("select at least one scientific input"))
    tau = T[]
    labels = String[]
    names = keys(selection)
    selected = map(names, values(selection)) do name, selector
        parameter = planned_parameter(prepared.plan, name)
        hasproperty(prepared.derivations, name) && throw(
            ArgumentError("parameter :$name is derived; select its independent inputs")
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
                typeof(getproperty(prepared.values, name)) !== prepared.layout.scalar_type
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

function _active_trait_set(bgc, prepared, selection)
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
    T = prepared.layout.scalar_type
    f = TraitParameterMap{
        T,typeof(numerical.numerics),typeof(slots),typeof(numerical.gather)
    }(
        numerical.numerics, slots, numerical.gather, length(tau), length(active)
    )
    return ActiveTraitSet(
        bgc, active, tau, labels, selection, prepared.explicit_override_keys, f, prepared
    )
end

function _check_trait_architecture(grid, arch)
    (isnothing(arch) || arch isa CPU) && (isnothing(grid) || architecture(grid) isa CPU) ||
        throw(
            ArgumentError(
                "active_traits requires a CPU model for construction-trait sensitivity"
            ),
        )
    return nothing
end

"""
    active_traits(definition::ModelDefinition; trait_selection, kwargs...)
    active_traits(family::AbstractModelFamily; trait_selection, kwargs...)
    active_traits(family::AbstractModelFamily, recipe::ModelRecipe; trait_selection, kwargs...)

Select continuous scientific inputs for sensitivity analysis in a fixed CPU model.
Construction keywords match `construct` for the corresponding source. Select all
applicable entries with `true`, individual vector entries with tuples of realized
SizeClass symbols, matrix entries with tuples of row-column symbols, and allometric
coefficients with a named tuple of coefficient names set to `true`. For example:

```julia
trait_selection = (;
    maximum_growth_rate=(; prefactor=true, exponent=true),
    optimum_predator_prey_ratio=true,
    detritus_remineralization=true,
)
```

Allometric coefficients act on SizeClasses governed by the selected law, including a
law supplied as a parameter override. Explicit numerical SizeClass overrides remain
fixed. For role-indexed construction vectors, the declared axis identifies applicable
entries of live derived outputs; a live output without that axis retains the full
construction storage axis, as does `axes=:plankton`.
Select independent inputs rather than live derived outputs. Trait labels and
`values` follow selection order; `active_parameters` contains the selected runtime
entries and applicable live derived outputs in parameter-plan order.

The returned [`ActiveTraitSet`](@ref) exposes `bgc`, `labels`, `values`,
`trait_selection`, `explicit_override_keys`, `active_parameters`, and `parameter_map`.
Use [`realize_trait_parameters`](@ref) for checked primal evaluation. The numerical
`parameter_map(tau)` checks vector length and indexing; runtime parameter validation belongs
to the checked primal call. It retains the floating-point element type of `values`.
The numerical map supports Enzyme differentiation with runtime activity enabled. Treat
the trait set metadata and base BGC as fixed; copy `values` before changing the trait vector.
"""
function active_traits(
    definition::ModelDefinition;
    trait_selection::NamedTuple,
    plankton_pfts=nothing,
    parameter_overrides::NamedTuple=(;),
    diagnostic_provider=nothing,
    sinking_tracers=nothing,
    open_bottom::Bool=true,
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
)
    _check_trait_architecture(grid, arch)
    bgc, _, prepared = _construct_process_definition(
        definition;
        plankton_pfts,
        parameter_overrides,
        diagnostic_provider,
        sinking_tracers,
        open_bottom,
        grid,
        arch,
        scalar_type,
    )
    return _active_trait_set(bgc, prepared, trait_selection)
end

function active_traits(
    family::AbstractModelFamily;
    trait_selection::NamedTuple,
    grid=nothing,
    arch=nothing,
    kwargs...,
)
    _check_trait_architecture(grid, arch)
    bgc, _, prepared = _construct_family_model(family; grid, arch, kwargs...)
    return _active_trait_set(bgc, prepared, trait_selection)
end

function active_traits(
    family::AbstractModelFamily,
    recipe::ModelRecipe;
    trait_selection::NamedTuple,
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
)
    _check_trait_architecture(grid, arch)
    bgc, _, prepared = _construct_recipe(family, recipe; grid, arch, scalar_type)
    return _active_trait_set(bgc, prepared, trait_selection)
end

"""
    realize_trait_parameters(traits, tau) -> p

Realize the dependent runtime parameter vector in `traits.active_parameters` order.
`tau` must be a one-based vector of finite values with the same floating-point element
type and length as `traits.values`. Pass `p` and that active set to `Runtime.parameterized`
or `Runtime.ode_problem`, using `traits.bgc`. Each call checks declared runtime parameter
domains and coupled constraints, and leaves the baseline unchanged. Model providers or
optimization setups are responsible for biological bounds on the scientific inputs.
"""
function realize_trait_parameters(traits::ActiveTraitSet, tau::AbstractVector)
    construction = traits.construction
    T = construction.layout.scalar_type
    length(tau) == length(traits.values) && eltype(tau) === T && all(isfinite, tau) ||
        throw(
            ArgumentError(
                "expected $(length(traits.values)) finite trait values with eltype $T"
            ),
        )
    Base.require_one_based_indexing(tau)
    f = traits.parameter_map
    resolved = _realized_trait_values(f, tau)
    checked = _checked_parameter_values(
        construction.canonical,
        construction.layout,
        construction.plan,
        resolved,
        f.numerics.derivations,
        construction.constraints,
    )
    p = _gather_runtime_vector(T, checked, f.gather, f.nruntime)
    all(isfinite, p) ||
        throw(ArgumentError("realized runtime parameter vector must be finite"))
    return p
end
