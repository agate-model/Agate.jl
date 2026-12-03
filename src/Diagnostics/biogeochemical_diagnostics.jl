# Standard scientific selectors are setup-time labels, not prognostic processes.
abstract type ScientificDiagnostic end
struct NPP <: ScientificDiagnostic end
struct Photosynthesis <: ScientificDiagnostic end
struct Respiration <: ScientificDiagnostic end
struct GrazingGain <: ScientificDiagnostic end
struct GrazingLoss <: ScientificDiagnostic end
struct MortalityLoss <: ScientificDiagnostic end
struct HeterotrophicProduction <: ScientificDiagnostic end
struct GrowthRelease <: ScientificDiagnostic end
struct Biosynthesis <: ScientificDiagnostic end
struct Tendency <: ScientificDiagnostic end

# Use the sign encoded by the compiler, not the sign of an evaluated rate.
_positive(weight) = weight isa Weight{1}
_reverse(weight::Weight{Sign}) where {Sign} = Weight{-Sign}(weight.operands)

function _standard_terms(entry, spec, selector, mappings)
    p, kind = spec.participants, entry.process_type
    # A provider can explicitly declare the gross reference-state processes used
    # for NPP, fixation and respiration. No implicit conversion to carbon.
    if selector in (NPP, Photosynthesis, Respiration)
        name = nameof(selector)
        if hasproperty(mappings, name)
            mapping = getproperty(mappings, name)
            hasproperty(mapping, entry.name) || return nothing
            hasproperty(p, :inventory) && p.inventory !== p.plankton && return nothing
            sign = getproperty(mapping, entry.name)
            role = hasproperty(p, :inventory) ? :inventory : :plankton
            return (p.plankton, role, (Weight{Int(sign)}(),))
        end
        # For the current implicit-respiration growth formulations, light-driven
        # growth before product routing is the native-unit NPP proxy.
        selector === NPP &&
        kind <: Growth &&
        any(f -> f isa Light, values(entry.factor_definitions)) || return nothing
        return (p.plankton, :plankton, (Weight{1}(),))
    elseif selector === GrazingLoss && kind <: Grazing && p.inventory === p.resource
        return (p.inventory, :inventory, (Weight{1}(),))
    elseif selector === MortalityLoss && kind <: Mortality && p.inventory === p.plankton
        return (p.inventory, :inventory, (Weight{1}(),))
    elseif (selector === GrazingGain && kind <: Grazing) ||
        (
            selector === HeterotrophicProduction &&
            kind <: Consumption &&
            !(kind <: Grazing)
        ) ||
        (selector === Biosynthesis && kind <: Consumption)
        weights = Tuple(
            weight for
            (target, weight) in spec.routes if target === p.consumer && _positive(weight)
        )
        isempty(weights) && return nothing
        return (p.consumer, :consumer, weights)
    elseif selector in (GrowthRelease, Biosynthesis) && kind <: Growth
        retained = Tuple(
            weight for
            (target, weight) in spec.routes if target === p.plankton && _positive(weight)
        )
        weights = if selector === GrowthRelease
            (Weight{1}(), map(_reverse, retained)...)
        else
            retained
        end
        return (p.plankton, :plankton, weights)
    end
    return nothing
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

# Both scientific rates and raw process contributions lower to ordinary fluxes.
function _routed_terms(fluxes, selector)
    isempty(fluxes) &&
        throw(ArgumentError("No $selector diagnostics match the selected tracers."))
    return group_fluxes(Tuple(fluxes))
end

function _standard_evaluator(bgc, selector, tracer, specific, normalize_by)
    selected = _resolve_tracers(bgc, tracer)
    mappings = bgc.metadata.production_processes
    if selector in (Photosynthesis, Respiration) && !hasproperty(mappings, nameof(selector))
        throw(
            ArgumentError(
                "Declare a $selector production mapping before selecting this diagnostic."
            ),
        )
    end
    if selector === NPP &&
        !hasproperty(mappings, :NPP) &&
        (hasproperty(mappings, :Photosynthesis) || hasproperty(mappings, :Respiration))
        throw(
            ArgumentError(
                "Declare an NPP mapping for explicit photosynthesis or respiration."
            ),
        )
    end
    fluxes = Pair[]
    for entry in _process_rates(bgc), spec in entry.rates
        row = _standard_terms(entry, spec, selector, mappings)
        isnothing(row) && continue
        target, role, weights = row
        _matches(target, selected) || continue
        rate = spec.rate
        if !isnothing(normalize_by) && normalize_by !== target
            rate = _specific_rate(rate, spec.participants, normalize_by, entry.name)
        elseif specific || !isnothing(normalize_by)
            rate = _specific_rate(rate, role, entry.name)
        end
        append!(fluxes, (target => FluxTerm(rate, weight) for weight in weights))
    end
    return _routed_terms(fluxes, selector)
end

struct ZeroDiagnostic end
@inline (::ZeroDiagnostic)(bgc, args) = zero(first(args))

function _raw_evaluator(bgc, selector, tracer, specific, normalize_by)
    selected = _resolve_tracers(bgc, tracer)
    process = selector === Tendency ? nothing : selector
    entries = _process_rates(bgc)
    process isa Symbol &&
        !any(entry -> _process_matches(entry, process), entries) &&
        throw(ArgumentError("Unknown process :$process."))
    fluxes = Pair[]
    for entry in entries
        _process_matches(entry, process) || continue
        for spec in entry.rates, (target, weight) in spec.routes
            _matches(target, selected) || continue
            rate = spec.rate
            if specific || !isnothing(normalize_by)
                denominator = isnothing(normalize_by) ? target : normalize_by
                rate = _specific_rate(rate, spec.participants, denominator, entry.name)
            end
            push!(fluxes, target => FluxTerm(rate, weight))
        end
    end
    if selector === Tendency
        targets = filter(
            name -> _matches(name, selected), required_biogeochemical_tracers(bgc)
        )
        isempty(targets) &&
            throw(ArgumentError("No Tendency diagnostics match the selected tracers."))
        grouped = group_fluxes(Tuple(fluxes); target_order=targets)
        return map(terms -> isempty(terms) ? (ZeroDiagnostic(),) : terms, grouped)
    end
    return _routed_terms(fluxes, selector)
end

# Factor diagnostics evaluate the same compiled FactorOps, including individual
# nutrient responses within a combined nutrient limitation. They are dimensionless.
struct DiagnosticFactor{F}
    factor::F
end
@inline (f::DiagnosticFactor)(bgc, args) = factor_op_value(f.factor, bgc, args)

function _factor_terms!(
    labels, terms, process, tracer, selector, definitions, operations, path=()
)
    for ((name, definition), op) in zip(pairs(definitions), operations)
        factor_path = (path..., name)
        if definition isa selector
            push!(labels, Symbol(join((process, tracer, factor_path...), "_")))
            push!(terms, (FluxTerm(DiagnosticFactor(op), Weight{1}()),))
        end
        if definition isa NutrientLimitation
            # Combined nutrient limitation takes a TupleOp of compiled responses.
            _factor_terms!(
                labels,
                terms,
                process,
                tracer,
                selector,
                definition.responses,
                compiled_subfactors(op, definition),
                factor_path,
            )
        end
    end
    return nothing
end

function _factor_evaluator(bgc, selector, tracer, specific)
    specific && throw(ArgumentError("Limitation factors are already dimensionless."))
    selected = _resolve_tracers(bgc, tracer)
    labels, terms = Symbol[], Any[]
    for entry in _process_rates(bgc)
        _process_matches(entry, Growth) || continue
        for spec in entry.rates
            target = spec.participants.plankton
            _matches(target, selected) || continue
            _factor_terms!(
                labels,
                terms,
                entry.name,
                target,
                selector,
                entry.factor_definitions,
                spec.rate.factors,
            )
        end
    end
    isempty(labels) &&
        throw(ArgumentError("No $selector growth factors match the selection."))
    return NamedTuple{Tuple(labels)}(Tuple(terms))
end

function _select_diagnostics(bgc, selector, tracer, specific, normalize_by)
    specific &&
        !isnothing(normalize_by) &&
        throw(ArgumentError("Choose either specific=true or normalize_by."))
    if !isnothing(normalize_by) && !(normalize_by in required_biogeochemical_tracers(bgc))
        throw(ArgumentError("normalize_by must name a realized tracer."))
    end
    if selector isa Type && selector <: ScientificDiagnostic && selector !== Tendency
        return _standard_evaluator(bgc, selector, tracer, specific, normalize_by)
    elseif selector in
        (Light, NutrientLimitation, Temperature, NutrientResponse, QuotaResponse)
        return _factor_evaluator(
            bgc, selector, tracer, specific || !isnothing(normalize_by)
        )
    end
    return _raw_evaluator(bgc, selector, tracer, specific, normalize_by)
end
