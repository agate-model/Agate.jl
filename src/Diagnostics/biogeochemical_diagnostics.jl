# Standard scientific selectors are setup-time labels, not prognostic processes.
struct NPP end
struct Photosynthesis end
struct Respiration end
struct GrazingGain end
struct GrazingLoss end
struct MortalityLoss end
struct HeterotrophicProduction end
struct GrowthRelease end
struct Biosynthesis end
struct Tendency end

# Use the sign encoded by the compiler, not the sign of an evaluated rate.
_positive(weight) = weight isa Weight{1}
_reverse(weight::Weight{Sign}) where {Sign} = Weight{-Sign}(weight.operands)

"""
    process_terms(bgc, process; participant=nothing, quantity=:net, reference=nothing,
                  filter=(kind, factors) -> true, tracer=nothing,
                  specific=false, normalize_by=nothing)

Prepare process contributions for a `diagnostic_terms` definition. Select processes
by name or type. Outputs are named tuples of tracer labels to scalar term tuples,
using native inventory units per second and current model parameters.

`:net` returns signed tracer routes. With a `participant` role, `:gross` returns its
unrouted rate, `:gain` its positive routes, and `:release` the gross rate minus those
gains. `reference` keeps inventory records matching that participant; for example,
`participant=:inventory, reference=:resource` selects reference prey inventories.
For growth, `participant=:plankton` groups biomass only. Select the chlorophyll
tracer through the ungrouped process to obtain its signed tendency.
The optional `filter` receives the process type and its authored factor definitions.

`tracer` selects output tracers or groups. `specific=true` analytically normalizes
by the named participant, or by each output tracer for ungrouped net routes.
`normalize_by` selects another realized denominator and is mutually exclusive with
`specific`. Unsupported or ambiguous analytical normalizations raise an error.

An unmatched process type returns an empty named tuple for composition. Unknown
process names and missing participant roles raise errors. The completed diagnostic
is validated by [`biogeochemical_diagnostics`](@ref).
"""
function process_terms(
    bgc,
    process;
    participant::Union{Nothing,Symbol}=nothing,
    quantity::Symbol=:net,
    reference::Union{Nothing,Symbol}=nothing,
    filter=(kind, factors) -> true,
    tracer=nothing,
    specific=false,
    normalize_by=nothing,
)
    bgc = _diagnostic_runtime(bgc)
    _validate_normalization(bgc, specific, normalize_by)
    quantity in (:net, :gross, :gain, :release) ||
        throw(ArgumentError("Unknown rate quantity :$quantity."))
    isnothing(participant) &&
        quantity !== :net &&
        throw(ArgumentError("Select a participant for :$quantity rates."))
    selected = _resolve_tracers(bgc, tracer)
    entries = _rate_specs_by_process(bgc)
    process isa Symbol &&
        !any(entry -> _process_matches(entry, process), entries) &&
        throw(ArgumentError("Unknown process :$process."))
    groups = flux_groups()
    for entry in entries
        _process_matches(entry, process) &&
        filter(entry.process_type, entry.factor_definitions) || continue
        for spec in entry.rate_specs
            rate_participants = spec.participants
            # Grouped growth counts only the reference inventory.
            if participant === :plankton &&
                entry.process_type <: Growth &&
                hasproperty(rate_participants, :inventory) &&
                rate_participants.inventory !== rate_participants.plankton
                continue
            end
            if !isnothing(reference)
                hasproperty(rate_participants, reference) || throw(
                    ArgumentError("Process :$(entry.name) has no :$reference participant."),
                )
                hasproperty(rate_participants, :inventory) &&
                    rate_participants.inventory !== rate_participants[reference] &&
                    continue
            end
            routes = if isnothing(participant)
                spec.routes
            else
                hasproperty(rate_participants, participant) || throw(
                    ArgumentError(
                        "Process :$(entry.name) has no :$participant participant."
                    ),
                )
                target = rate_participants[participant]
                _matches(target, selected) || continue
                weights = if quantity === :gross
                    (Weight{1}(),)
                else
                    routed = Tuple(
                        weight for (to, weight) in spec.routes if
                        to === target && (quantity === :net || _positive(weight))
                    )
                    if quantity === :release
                        (Weight{1}(), map(_reverse, routed)...)
                    else
                        routed
                    end
                end
                (target => weight for weight in weights)
            end
            for (target, weight) in routes
                _matches(target, selected) || continue
                rate = spec.rate
                if specific || !isnothing(normalize_by)
                    denominator = isnothing(normalize_by) ? target : normalize_by
                    rate = if !isnothing(participant) && denominator === target
                        _specific_rate(rate, participant, entry.name)
                    else
                        _specific_rate(rate, rate_participants, denominator, entry.name)
                    end
                end
                add_flux!(groups, target, rate, weight)
            end
        end
    end
    return grouped_terms(groups)
end

# Built-ins use the same term selection and extension hook as model providers.
function diagnostic_terms(::Nothing, bgc, ::Type{NPP}; kwargs...)
    if !isnothing(diagnostic_terms(bgc, Photosynthesis; kwargs...)) ||
        !isnothing(diagnostic_terms(bgc, Respiration; kwargs...))
        throw(
            ArgumentError(
                "Define NPP explicitly for models with photosynthesis or respiration diagnostics.",
            ),
        )
    end
    return process_terms(
        bgc,
        Growth;
        participant=:plankton,
        quantity=:gross,
        filter=(kind, factors) ->
            kind <: Growth{<:Photoacclimation} || any(f -> f isa Light, values(factors)),
        kwargs...,
    )
end

diagnostic_terms(::Nothing, bgc, ::Type{Photosynthesis}; kwargs...) = nothing
diagnostic_terms(::Nothing, bgc, ::Type{Respiration}; kwargs...) = nothing

function diagnostic_terms(::Nothing, bgc, ::Type{GrazingLoss}; kwargs...)
    return process_terms(
        bgc,
        Grazing;
        participant=:inventory,
        quantity=:gross,
        reference=:resource,
        kwargs...,
    )
end
function diagnostic_terms(::Nothing, bgc, ::Type{MortalityLoss}; kwargs...)
    return process_terms(
        bgc,
        Mortality;
        participant=:inventory,
        quantity=:gross,
        reference=:plankton,
        kwargs...,
    )
end
function diagnostic_terms(::Nothing, bgc, ::Type{GrazingGain}; kwargs...)
    return process_terms(bgc, Grazing; participant=:consumer, quantity=:gain, kwargs...)
end
function diagnostic_terms(::Nothing, bgc, ::Type{HeterotrophicProduction}; kwargs...)
    return process_terms(
        bgc,
        Consumption;
        participant=:consumer,
        quantity=:gain,
        filter=(kind, factors) -> !(kind <: Grazing),
        kwargs...,
    )
end
function diagnostic_terms(::Nothing, bgc, ::Type{GrowthRelease}; kwargs...)
    return process_terms(bgc, Growth; participant=:plankton, quantity=:release, kwargs...)
end
function diagnostic_terms(::Nothing, bgc, ::Type{Biosynthesis}; kwargs...)
    growth = process_terms(bgc, Growth; participant=:plankton, quantity=:gain, kwargs...)
    consumption = process_terms(
        bgc, Consumption; participant=:consumer, quantity=:gain, kwargs...
    )
    labels = union(keys(growth), keys(consumption))
    return (;
        (
            label => (get(growth, label, ())..., get(consumption, label, ())...) for
            label in labels
        )...
    )
end

function _specific_rate(rate, role, process)
    role in _specific_roles(rate) ||
        throw(ArgumentError("No analytic specific rate for $process, role :$role."))
    return SpecificRate(role, rate)
end

function _specific_rate(rate, participants, denominator, process)
    roles = filter(_specific_roles(rate)) do role
        return hasproperty(participants, role) && participants[role] === denominator
    end
    length(roles) == 1 || throw(
        ArgumentError(
            "No unambiguous analytic rate for $process normalized by :$denominator."
        ),
    )
    return SpecificRate(only(roles), rate)
end

struct ZeroDiagnostic end
@inline (::ZeroDiagnostic)(bgc, args) = zero(first(args))

function _raw_evaluator(bgc, selector, tracer, specific, normalize_by)
    process = selector === Tendency ? nothing : selector
    grouped = process_terms(bgc, process; tracer, specific, normalize_by)
    if selector === Tendency
        selected = _resolve_tracers(bgc, tracer)
        targets = filter(
            name -> _matches(name, selected), required_biogeochemical_tracers(bgc)
        )
        isempty(targets) &&
            throw(ArgumentError("No Tendency diagnostics match the selected tracers."))
        return NamedTuple{targets}(
            Tuple(get(grouped, name, (ZeroDiagnostic(),)) for name in targets)
        )
    end
    isempty(grouped) &&
        throw(ArgumentError("No $selector diagnostics match the selected tracers."))
    return grouped
end

# Factor diagnostics evaluate the same compiled FactorOps, including individual
# nutrient responses within a combined nutrient limitation. They are dimensionless.
function _factor_terms!(
    labels, terms, process, tracer, selector, definitions, operations, path=()
)
    for ((name, definition), op) in zip(pairs(definitions), operations)
        factor_path = (path..., name)
        if definition isa selector
            push!(labels, Symbol(join((process, tracer, factor_path...), "_")))
            push!(terms, (op,))
        end
        # The source groups return tuples of contributions, not scalar diagnostics.
        definition isa NutrientLimitation{CappedSum} && continue
        subfactors = factor_subfactors(definition)
        isempty(subfactors) || _factor_terms!(
            labels,
            terms,
            process,
            tracer,
            selector,
            subfactors,
            compiled_subfactors(op, definition),
            factor_path,
        )
    end
    return nothing
end

function _factor_evaluator(bgc, selector, tracer, specific)
    specific && throw(ArgumentError("Limitation factors are already dimensionless."))
    selected = _resolve_tracers(bgc, tracer)
    labels, terms = Symbol[], Any[]
    for entry in _rate_specs_by_process(bgc)
        _process_matches(entry, Growth) || continue
        for spec in entry.rate_specs
            target = spec.participants.plankton
            _matches(target, selected) || continue
            _factor_terms!(
                labels,
                terms,
                entry.name,
                target,
                selector,
                entry.factor_definitions,
                growth_factors(spec.rate),
            )
        end
    end
    isempty(labels) &&
        throw(ArgumentError("No $selector growth factors match the selection."))
    return NamedTuple{Tuple(labels)}(Tuple(terms))
end

function _validate_normalization(bgc, specific, normalize_by)
    specific &&
        !isnothing(normalize_by) &&
        throw(ArgumentError("Choose either specific=true or normalize_by."))
    if !isnothing(normalize_by) && !(normalize_by in required_biogeochemical_tracers(bgc))
        throw(ArgumentError("normalize_by must name a realized tracer."))
    end
    return nothing
end
