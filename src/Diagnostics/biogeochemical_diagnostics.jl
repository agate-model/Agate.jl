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

function _specific_rate(group, role)
    role in _specific_roles(group.rate) ||
        throw(ArgumentError("No analytic specific rate for $(group.process), role :$role."))
    return SpecificRate(role, group.rate)
end

function _standard_evaluator(bgc, selector, tracer, specific)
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
    labels = Symbol[]
    terms = Vector{Any}[]
    for group in _diagnostic_groups(bgc)
        row = _standard_terms(group, selector, mappings)
        isnothing(row) && continue
        target, role, weights = row
        _matches(target, selected) || continue
        rate = specific ? _specific_rate(group, role) : group.rate
        i = findfirst(==(target), labels)
        if isnothing(i)
            push!(labels, target)
            push!(terms, Any[])
            i = length(labels)
        end
        append!(terms[i], (FluxTerm(rate, weight) for weight in weights))
    end
    isempty(labels) && throw(
        ArgumentError("No $selector diagnostics are represented for the selected tracers."),
    )
    return _diagnostic_evaluator(bgc, Tuple(labels), Tuple(Tuple.(terms)))
end

# Resolve the normalizer from a selected target or from the sole supported role.
# Raw grazing without a target is ambiguous: use GrazingGain or GrazingLoss.
function _raw_specific_role(group, target)
    roles = _specific_roles(group.rate)
    matched = filter(
        role ->
            hasproperty(group.participants, role) &&
            (isnothing(target) || getproperty(group.participants, role) === target),
        roles,
    )
    length(matched) == 1 || throw(
        ArgumentError(
            "Specific rate for $(group.process) is ambiguous or unsupported; select a focal tracer or a scientific gain/loss diagnostic.",
        ),
    )
    return only(matched)
end

function _raw_evaluator(bgc, selector, tracer, specific)
    routed = selector === Tendency || !isnothing(tracer)
    process = selector === Tendency ? nothing : selector
    return _process_diagnostics(
        bgc; process, tracer, quantity=routed ? :tendency : :flux, specific
    )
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
    return ProcessDiagnostics(
        bgc,
        labels,
        terms,
        Val(required_biogeochemical_tracers(bgc)),
        Val(required_biogeochemical_auxiliary_fields(bgc)),
    )
end

function _select_diagnostics(bgc, selector, tracer, specific)
    if selector isa Type && selector <: ScientificDiagnostic && selector !== Tendency
        return _standard_evaluator(bgc, selector, tracer, specific)
    elseif selector in
        (Light, NutrientLimitation, Temperature, NutrientResponse, QuotaResponse)
        return _factor_evaluator(bgc, selector, tracer, specific)
    end
    return _raw_evaluator(bgc, selector, tracer, specific)
end

"""
    biogeochemical_diagnostics(bgc, results, selector; tracer=nothing, specific=false,
                               auxiliary=(;), times=nothing)

Evaluate biological rates or limitation factors at saved times of a SciML solution or
BoxModel output (a NamedTuple of one-cell `FieldTimeSeries`). Supply the original
auxiliary forcing for SciML; for BoxModel, include saved auxiliary series or supply
constant/time-dependent forcing explicitly. `times` selects or interpolates SciML
states and selects saved BoxModel times. Use the realized/parameterized BGC from the run.

Select a standard diagnostic (`NPP`, `GrazingGain`, `GrazingLoss`, `MortalityLoss`,
`HeterotrophicProduction`, `Exudation`, `Biosynthesis`, `Photosynthesis`, `Respiration`),
a process type/name (or tuple), `Tendency`, or a factor type (`Light`,
`NutrientLimitation`, `Temperature`, `NutrientResponse`, `QuotaResponse`). `tracer`
selects a realized tracer, group, PFT or size class. Standard gains/losses are positive
magnitudes, aggregated by reference biomass tracer; raw processes with a tracer or
`Tendency` return signed routed contributions. `specific=true` uses analytic rate
factors with the focal biomass as denominator. Unsupported or ambiguous selections error.

Return `(times, keys, values)`: one tuple of values per time, in the order of `keys`.
Standard rate keys are tracer symbols; raw process/factor keys describe each contribution.
Rates are in the model's native inventory units per second, or s^-1 when normalized.
NPP defaults to light-driven gross Growth before product routing, assuming respiration
is implicit; this is a nitrogen-unit production proxy in nitrogen-based models.
Explicit fixation/respiration requires provider `ModelFamilies.production_processes`
mappings. No implicit carbon conversion or gross photosynthesis inference is performed.
"""
function biogeochemical_diagnostics(
    bgc,
    results,
    selector;
    tracer=nothing,
    specific::Bool=false,
    auxiliary=(;),
    times=nothing,
)
    d = _select_diagnostics(bgc, selector, tracer, specific)
    return _diagnostic_trajectory(d, bgc, results, times, auxiliary)
end

function _diagnostic_trajectory(d, bgc, results, times, auxiliary)
    times = isnothing(times) ? results.t : times
    return _trajectory_values(d, bgc, times, _solution_states(results, times), auxiliary)
end

function _diagnostic_trajectory(d, bgc, results::NamedTuple, times, auxiliary)
    # A simple (t, u) history also follows the saved SciML trajectory convention.
    if hasproperty(results, :t) && hasproperty(results, :u)
        sample_times = isnothing(times) ? results.t : times
        indices = _saved_indices(results.t, sample_times)
        return _trajectory_values(
            d, bgc, sample_times, map(i -> results.u[i], indices), auxiliary
        )
    end
    tracer_names = required_biogeochemical_tracers(bgc)
    fields = map(name -> getproperty(results, name), tracer_names)
    saved_times = first(fields).times
    sample_times = isnothing(times) ? saved_times : times
    indices = _saved_indices(saved_times, sample_times)
    for field in fields
        _validate_box_series(field, saved_times)
    end
    aux_names = required_biogeochemical_auxiliary_fields(bgc)
    drivers = map(aux_names) do name
        if hasproperty(results, name)
            field = getproperty(results, name)
            _validate_box_series(field, saved_times)
            return field
        end
        hasproperty(auxiliary, name) ||
            throw(ArgumentError("Missing saved auxiliary field :$name."))
        return getproperty(auxiliary, name)
    end
    values = map(indices, sample_times) do i, t
        state = map(field -> field[1, 1, 1, i], fields)
        aux = map(driver -> _box_driver(driver, i, t), drivers)
        return _evaluate_diagnostics(d, bgc, state, aux)
    end
    return (; times=collect(sample_times), keys=keys(d), values)
end

function _saved_indices(saved_times, times)
    times == saved_times && return eachindex(saved_times)
    return map(times) do t
        i = findfirst(==(t), saved_times)
        isnothing(i) && throw(ArgumentError("Time $t is not a saved time."))
        return i
    end
end

function _validate_box_series(field, times)
    field isa FieldTimeSeries ||
        throw(ArgumentError("BoxModel results must contain FieldTimeSeries."))
    size(field.grid) == (1, 1, 1) ||
        throw(ArgumentError("Expected a one-cell BoxModel grid."))
    field.times == times || throw(ArgumentError("Saved fields must have matching times."))
    return nothing
end
_box_driver(field::FieldTimeSeries, i, t) = field[1, 1, 1, i]
_box_driver(f::Function, i, t) = f(t)
_box_driver(value, i, t) = value
