using ..Library.Allometry: cast_paramdef
using ..Runtime: active_parameters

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

function _allometric_trait_slots!(tau, labels, prepared, parameter, selection)
    name = parameter.name
    provider = parameter.definition.default
    provider isa DiameterIndexedVectorDefault ||
        throw(ArgumentError("parameter :$name has no diameter-indexed allometric law"))
    override = get(prepared.parameter_overrides, name, nothing)
    law = if isnothing(override) || override isa NamedTuple
        provider.value
    else
        override
    end
    law isa AllometricParam && law.coeffs isa NamedTuple ||
        throw(ArgumentError("parameter :$name has no active allometric law"))
    T = eltype(tau)
    axis = only(parameter.storage_labels)
    fixed = override isa NamedTuple ? keys(override) : ()
    indices = Tuple(i for i in eachindex(axis) if axis[i] ∉ fixed)
    isempty(indices) && throw(
        ArgumentError("all SizeClasses of parameter :$name are explicitly overridden")
    )
    _require_allometric_diameters(parameter, parameter.storage_diameters, law, indices)
    diameters = map(i -> T(parameter.storage_diameters[i]), indices)
    isempty(selection) && throw(ArgumentError("select at least one coefficient of :$name"))
    coefficients = map(keys(selection), values(selection)) do coefficient, selected
        hasproperty(law.coeffs, coefficient) && selected === true ||
            throw(ArgumentError("select a coefficient of :$name with $coefficient=true"))
        value = getproperty(law.coeffs, coefficient)
        value isa Real || throw(ArgumentError("coefficient :$coefficient must be scalar"))
        _validate_trait_input(value, name)
        push!(tau, value)
        push!(labels, "$name.$coefficient")
        return length(tau)
    end
    return AllometricTraitSlots(
        cast_paramdef(T, law), indices, diameters, NamedTuple{keys(selection)}(coefficients)
    )
end

function _runtime_trait_slots!(tau, labels, bgc, parameter, baseline, selector)
    name = parameter.name
    active = active_parameters(bgc; NamedTuple{(name,)}((selector,))...)
    isempty(active) && throw(ArgumentError("select at least one entry of :$name"))
    offset = length(tau)
    append!(tau, active.values)
    append!(labels, active.labels)
    selection = getproperty(active.map, name)
    selection isa Int && return offset + selection
    indices = zeros(Int, size(baseline))
    for slot in selection
        indices[slot.indices...] = offset + slot.active_index
    end
    return parameter.rank == 1 ? Tuple(indices) : indices
end

function _trait_slots(bgc, prepared, selection)
    T = prepared.layout.scalar_type
    T <: AbstractFloat ||
        throw(ArgumentError("trait realization requires floating-point parameters"))
    isempty(selection) && throw(ArgumentError("select at least one scientific input"))
    tau = T[]
    labels = String[]
    slots = map(keys(selection), values(selection)) do name, selector
        parameter = planned_parameter(prepared.plan, name)
        hasproperty(prepared.derivations, name) && throw(
            ArgumentError("parameter :$name is derived; select its independent inputs")
        )
        baseline = getproperty(prepared.values, name)
        _validate_trait_input(baseline, name)
        if selector isa NamedTuple
            return _allometric_trait_slots!(tau, labels, prepared, parameter, selector)
        elseif parameter.runtime_bound
            return _runtime_trait_slots!(tau, labels, bgc, parameter, baseline, selector)
        elseif parameter.rank == 0
            selector === true ||
                throw(ArgumentError("select scalar trait :$name with true"))
            push!(tau, baseline)
            push!(labels, string(name))
            return length(tau)
        end
        selector isa Tuple &&
        !isempty(selector) &&
        all(x -> x isa Symbol, selector) &&
        allunique(selector) || throw(
            ArgumentError(
                "select vector trait :$name with a nonempty tuple of distinct SizeClass symbols",
            ),
        )
        axis = only(parameter.storage_labels)
        indices = zeros(Int, length(axis))
        for label in selector
            i = findfirst(==(label), axis)
            isnothing(i) && throw(
                ArgumentError(
                    "unknown SizeClass :$label for trait :$name; expected one of $axis"
                ),
            )
            push!(tau, baseline[i])
            push!(labels, "$name.$label")
            indices[i] = length(tau)
        end
        return Tuple(indices)
    end
    return NamedTuple{keys(selection)}(slots), tau, Tuple(labels)
end

function _trait_runtime_selection(prepared, selection, slots)
    traits = keys(selection)
    derived = Tuple(
        name for name in keys(prepared.derivations) if begin
            parameter = planned_parameter(prepared.plan, name)
            parameter.runtime_bound &&
                any(dep -> dep in traits, parameter.definition.default.deps)
        end
    )
    for trait in traits
        planned_parameter(prepared.plan, trait).runtime_bound && continue
        any(
            name -> trait in planned_parameter(prepared.plan, name).definition.default.deps,
            derived,
        ) || throw(
            ArgumentError(
                "construction trait :$trait has no live derived runtime output (check explicit output overrides)",
            ),
        )
    end
    targets = Tuple(
        name for (name, parameter) in pairs(prepared.plan.parameters) if
        parameter.runtime_bound && (name in traits || name in derived)
    )
    return NamedTuple{targets}(
        map(targets) do name
            parameter = planned_parameter(prepared.plan, name)
            if name in traits
                slot = getproperty(slots, name)
                if slot isa AllometricTraitSlots
                    axis = only(parameter.storage_labels)
                    return map(i -> axis[i], slot.indices)
                end
                return getproperty(selection, name)
            elseif parameter.rank == 0
                typeof(getproperty(prepared.values, name)) ===
                prepared.layout.scalar_type || throw(
                    ArgumentError(
                        "derived runtime parameter :$name must be a continuous numeric value",
                    ),
                )
                return true
            end
            parameter.rank == 1 && return only(parameter.storage_labels)
            return parameter.applicability
        end,
    )
end

function _active_trait_set(bgc, prepared, selection)
    slots, tau, labels = _trait_slots(bgc, prepared, selection)
    runtime_selection = _trait_runtime_selection(prepared, selection, slots)
    active = active_parameters(bgc; runtime_selection...)
    numerical = _prepare_trait_realization(prepared, keys(selection), active)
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
Construction keywords match `construct` for the corresponding source. Select scalar
inputs with `true`, vector entries with tuples of realized SizeClass symbols, matrix
entries with tuples of row-column symbols, and allometric coefficients with a named tuple
of coefficient names set to `true`. For example:

```julia
trait_selection = (;
    maximum_growth_rate=(; prefactor=true, exponent=true),
    optimum_predator_prey_ratio=(:Z_1,),
    detritus_remineralization=true,
)
```

Allometric coefficients act on SizeClasses governed by the selected law, including a
law supplied as a parameter override. Explicit numerical SizeClass overrides remain
fixed. Select independent inputs rather than live derived outputs. Trait labels and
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
