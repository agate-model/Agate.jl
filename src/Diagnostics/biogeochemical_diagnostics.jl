# Standard scientific selectors are setup-time labels, not prognostic processes.
abstract type ScientificDiagnostic end
struct NPP <: ScientificDiagnostic end
struct Photosynthesis <: ScientificDiagnostic end
struct Respiration <: ScientificDiagnostic end
struct GrazingGain <: ScientificDiagnostic end
struct GrazingLoss <: ScientificDiagnostic end
struct MortalityLoss <: ScientificDiagnostic end
struct HeterotrophicProduction <: ScientificDiagnostic end
struct Exudation <: ScientificDiagnostic end
struct Biosynthesis <: ScientificDiagnostic end
struct Tendency <: ScientificDiagnostic end

# Use the sign encoded by the compiler, not the sign of an evaluated rate.
_positive(weight) = weight isa Weight{1}
_reverse(weight::Weight{Sign}) where {Sign} = Weight{-Sign}(weight.operands)

function _standard_terms(group, selector, mappings)
    p, kind = group.participants, group.process_type
    # A provider can explicitly declare the gross reference-state processes used
    # for NPP, fixation and respiration. No implicit conversion to carbon.
    if selector in (NPP, Photosynthesis, Respiration)
        name = nameof(selector)
        if hasproperty(mappings, name)
            mapping = getproperty(mappings, name)
            hasproperty(mapping, group.process) || return nothing
            hasproperty(p, :plankton) || throw(
                ArgumentError(
                    "Mapped production processes must identify a :plankton participant."
                ),
            )
            hasproperty(p, :inventory) && p.inventory !== p.plankton && return nothing
            sign = getproperty(mapping, group.process)
            sign isa Integer && !(sign isa Bool) && sign in (-1, 1) ||
                throw(ArgumentError("Production coefficients must be +1 or -1."))
            role = hasproperty(p, :inventory) ? :inventory : :plankton
            return (p.plankton, role, (Weight{Int(sign)}(),))
        end
        # For the current implicit-respiration growth formulations, light-driven
        # growth before product routing is the native-unit NPP proxy.
        selector === NPP &&
        kind <: Growth &&
        any(f -> f isa Light, values(group.factor_definitions)) || return nothing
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
            f.weight for f in group.fluxes if f.target === p.consumer && _positive(f.weight)
        )
        isempty(weights) && return nothing
        return (p.consumer, :consumer, weights)
    elseif selector in (Exudation, Biosynthesis) && kind <: Growth
        retained = Tuple(
            f.weight for f in group.fluxes if f.target === p.plankton && _positive(f.weight)
        )
        weights =
            selector === Exudation ? (Weight{1}(), map(_reverse, retained)...) : retained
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
function _routed_evaluator(bgc, fluxes, selector)
    isempty(fluxes) &&
        throw(ArgumentError("No $selector diagnostics match the selected tracers."))
    grouped = group_fluxes(Tuple(fluxes))
    terms = map(fluxes -> compile_tendency(fluxes).terms, values(grouped))
    return _diagnostic_evaluator(bgc, keys(grouped), terms)
end

function _standard_evaluator(bgc, selector, tracer, specific, normalize_by)
    selected = _resolve_tracers(bgc, tracer)
    mappings = bgc.metadata.production_processes
    if selector === NPP &&
        !hasproperty(mappings, :NPP) &&
        (hasproperty(mappings, :Photosynthesis) || hasproperty(mappings, :Respiration))
        throw(
            ArgumentError(
                "Declare an NPP mapping for explicit photosynthesis or respiration."
            ),
        )
    end
    if selector in (NPP, Photosynthesis, Respiration) &&
        hasproperty(mappings, nameof(selector))
        known = Set(entry.name for entry in _process_fluxes(bgc))
        all(in(known), keys(getproperty(mappings, nameof(selector)))) ||
            throw(ArgumentError("Unknown process in the provider's $selector mapping."))
    end
    fluxes = FluxSpec[]
    for group in _diagnostic_groups(bgc)
        row = _standard_terms(group, selector, mappings)
        isnothing(row) && continue
        target, role, weights = row
        _matches(target, selected) || continue
        rate = group.rate
        if !isnothing(normalize_by) && normalize_by !== target
            rate = _specific_rate(rate, group.participants, normalize_by, group.process)
        elseif specific || !isnothing(normalize_by)
            rate = _specific_rate(rate, role, group.process)
        end
        append!(fluxes, (FluxSpec(target, rate, weight) for weight in weights))
    end
    return _routed_evaluator(bgc, fluxes, selector)
end

function _raw_evaluator(bgc, selector, tracer, specific, normalize_by)
    selected = _resolve_tracers(bgc, tracer)
    process = selector === Tendency ? nothing : selector
    fluxes = FluxSpec[]
    for entry in _process_fluxes(bgc)
        _process_matches(entry, process) || continue
        for flux in entry.fluxes
            _matches(flux.target, selected) || continue
            rate = flux.rate
            if specific || !isnothing(normalize_by)
                denominator = isnothing(normalize_by) ? flux.target : normalize_by
                rate = _specific_rate(rate, flux.participants, denominator, entry.name)
            end
            push!(fluxes, FluxSpec(flux.target, rate, flux.weight))
        end
    end
    return _routed_evaluator(bgc, fluxes, selector)
end

# Factor diagnostics evaluate the same compiled FactorOps, including individual
# nutrient responses within a combined nutrient limitation. They are dimensionless.
struct DiagnosticFactor{F}
    factor::F
end
@inline (f::DiagnosticFactor)(bgc, args) = factor_op_value(f.factor, bgc, args)

function _factor_terms!(labels, terms, group, selector, definitions, operations, path=())
    for ((name, definition), op) in zip(pairs(definitions), operations)
        factor_path = (path..., name)
        if definition isa selector
            push!(
                labels,
                (; group.process, tracer=group.participants.plankton, factor=factor_path),
            )
            push!(terms, (FluxTerm(DiagnosticFactor(op), Weight{1}()),))
        end
        if definition isa NutrientLimitation
            # Combined nutrient limitation takes a TupleOp of compiled responses.
            _factor_terms!(
                labels,
                terms,
                group,
                selector,
                definition.responses,
                first(op.operands).operands,
                factor_path,
            )
        end
    end
    return nothing
end

function _factor_evaluator(bgc, selector, tracer, specific)
    specific && throw(ArgumentError("Limitation factors are already dimensionless."))
    selected = _resolve_tracers(bgc, tracer)
    labels, terms = NamedTuple[], Any[]
    for group in _diagnostic_groups(bgc; selected_process=Growth)
        _matches(group.participants.plankton, selected) || continue
        _factor_terms!(
            labels, terms, group, selector, group.factor_definitions, group.rate.factors
        )
    end
    isempty(labels) && throw(ArgumentError("No $selector factors match the selection."))
    return _diagnostic_evaluator(bgc, Tuple(labels), Tuple(terms))
end

function _diagnostic_evaluator(bgc, labels, terms)
    return (;
        labels,
        terms,
        tracers=Val(required_biogeochemical_tracers(bgc)),
        auxiliaries=required_biogeochemical_auxiliary_fields(bgc),
    )
end

function _select_diagnostics(bgc, selector, tracer, specific, normalize_by)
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
