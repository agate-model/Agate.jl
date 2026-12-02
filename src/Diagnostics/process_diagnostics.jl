# All name resolution and selection occurs on the host. The selected evaluator
# contains only concrete callables, using the same operands as the tendencies.

function _process_fluxes(bgc)
    hasproperty(bgc, :metadata) && hasproperty(bgc.metadata, :process_fluxes) || throw(
        ArgumentError(
            "Process diagnostics require a constructed Agate model with host metadata."
        ),
    )
    return bgc.metadata.process_fluxes
end

# A rate can contribute to several tracers, including multiple contributions to
# the same tracer. Group these terms before exposing the gross rate exactly once.
function _diagnostic_groups(bgc; selected_process=nothing)
    groups = NamedTuple[]
    for (process, fluxes) in _process_fluxes(bgc)
        _matches(process, selected_process) || continue
        local_groups = NamedTuple[]
        for flux in fluxes
            i = findfirst(local_groups) do group
                return group.participants == flux.participants && group.rate === flux.rate
            end
            if isnothing(i)
                push!(
                    local_groups,
                    (;
                        process,
                        participants=flux.participants,
                        rate=flux.rate,
                        fluxes=Any[flux],
                    ),
                )
            else
                push!(local_groups[i].fluxes, flux)
            end
        end
        for (index, group) in enumerate(local_groups)
            push!(groups, merge(group, (; index)))
        end
    end
    return groups
end

_specific_roles(rate) = ()
_specific_roles(rate::RateOp) = specific_rate_roles(rate.formulation)

function _diagnostic_description(group)
    targets = Tuple(unique([flux.target for flux in group.fluxes]))
    roles = Tuple(
        role for
        role in _specific_roles(group.rate) if hasproperty(group.participants, role)
    )
    return (; group.process, group.participants, group.index, targets, specific_roles=roles)
end

"""
    diagnostic_catalogue(bgc)

Discover the declared process names, realized participant tracers, routed target
tracers, and supported specific-rate normalization roles. `index` distinguishes
rate instances within each process. The catalogue is host-side setup information.
"""
diagnostic_catalogue(bgc) = map(_diagnostic_description, _diagnostic_groups(bgc))

struct SpecificRate{Role,Rate}
    rate::Rate
end
SpecificRate(role::Symbol, rate) = SpecificRate{role,typeof(rate)}(rate)

@inline function (specific::SpecificRate{Role})(bgc, args) where {Role}
    rate = specific.rate
    values = operand_values(rate.operands, bgc, args)
    value = process_specific_rate(rate.formulation, Val(Role), values...)
    return apply_rate_factors(rate.factors, bgc, args, value)
end

struct RoutedRate{Terms}
    terms::Terms
end
@inline (rate::RoutedRate)(bgc, args) = _sum_fluxes(rate.terms, bgc, args)

struct ProcessDiagnostics{BGC,Keys,Evaluators,Tracers,Auxiliaries}
    bgc::BGC
    labels::Keys
    evaluators::Evaluators
    tracers::Tracers
    auxiliaries::Auxiliaries
end

Base.keys(d::ProcessDiagnostics) = d.labels

_matches(value, filter::Nothing) = true
_matches(value, filter::Symbol) = value === filter
_matches(value, filter::Tuple) = value in filter

function _diagnostic_matches(group, process, participants)
    _matches(group.process, process) || return false
    return all(pairs(participants)) do (role, tracer)
        return hasproperty(group.participants, role) &&
               _matches(getproperty(group.participants, role), tracer)
    end
end

"""
    process_diagnostics(bgc; process=nothing, participants=(;), tracer=nothing,
                        quantity=:flux, normalization=nothing)

Build a reusable local evaluator. Select a declared process (or tuple of names),
realized participant roles (e.g. `(consumer=:Z_1, resource=:P_1)`), and/or a routed
tracer. Quantities are `:flux` (gross rate, once per rate instance), `:tendency`
(signed, routed contribution per target), `:specific_rate` (gross rate per unit
participant), and `:specific_tendency` (signed contribution per unit participant).
For specific quantities, `normalization` selects a role, or `nothing` selects
all supported roles. A `tracer` filter is only valid for tendency quantities.
An empty selection raises an error. `keys(d)` describes the returned tuple entries.

Evaluate `d(state; auxiliary=(;), t=0)` with a named tuple of tracer values or a
vector/tuple in the model's tracer order. Auxiliaries follow `ode_problem`: named
scalar values or functions of time. Pass `p` and `active_parameters` as in
`Runtime.ode_problem` to use a current active parameter vector, or construct the
evaluator from an already parameterized BGC. `d(state, bgc; ...)` reuses the
selection with a parameterized wrapper of the same constructed model.
"""
function process_diagnostics(
    bgc;
    process=nothing,
    participants::NamedTuple=(;),
    tracer=nothing,
    quantity=:flux,
    normalization=nothing,
)
    quantity in (:flux, :tendency, :specific_rate, :specific_tendency) ||
        throw(ArgumentError("Unknown diagnostic quantity :$quantity."))
    specific = quantity in (:specific_rate, :specific_tendency)
    routed = quantity in (:tendency, :specific_tendency)
    isnothing(normalization) ||
        specific ||
        throw(ArgumentError("Normalization requires a specific diagnostic quantity."))
    isnothing(tracer) ||
        routed ||
        throw(ArgumentError("A tracer filter requires a tendency diagnostic quantity."))

    labels = NamedTuple[]
    evaluators = Any[]
    for group in _diagnostic_groups(bgc; selected_process=process)
        _diagnostic_matches(group, process, participants) || continue
        description = _diagnostic_description(group)
        roles = specific ? description.specific_roles : (nothing,)
        for role in roles
            _matches(role, normalization) || continue
            rate = specific ? SpecificRate(role, group.rate) : group.rate
            normalizer = specific ? getproperty(group.participants, role) : nothing
            targets = routed ? description.targets : (nothing,)
            for target in targets
                _matches(target, tracer) || continue
                evaluator = if routed
                    terms = Tuple(
                        FluxTerm(rate, flux.weight) for
                        flux in group.fluxes if flux.target === target
                    )
                    RoutedRate(terms)
                else
                    rate
                end
                push!(
                    labels,
                    (;
                        group.process,
                        group.participants,
                        group.index,
                        quantity,
                        tracer=target,
                        normalization=role,
                        normalizer,
                    ),
                )
                push!(evaluators, evaluator)
            end
        end
    end
    isempty(evaluators) &&
        throw(ArgumentError("No process diagnostics match the selection."))
    return ProcessDiagnostics(
        bgc,
        Tuple(labels),
        Tuple(evaluators),
        Val(required_biogeochemical_tracers(bgc)),
        Val(required_biogeochemical_auxiliary_fields(bgc)),
    )
end

@inline function _diagnostic_inputs(::Val{Names}, state::NamedTuple) where {Names}
    return values(NamedTuple{Names}(state))
end
@inline function _diagnostic_inputs(::Val{Names}, state) where {Names}
    length(state) == length(Names) ||
        throw(DimensionMismatch("Expected $(length(Names)) tracer values."))
    state isa AbstractArray && Base.require_one_based_indexing(state)
    return ntuple(i -> state[i], Val(length(Names)))
end

@inline _diagnostic_auxiliary_source(::Val{Names}, auxiliary) where {Names} =
    ode_auxiliary_source(Names, auxiliary)

@inline function _evaluate_diagnostics(d, bgc, state, aux)
    args = (_diagnostic_inputs(d.tracers, state)..., aux...)
    return map(evaluator -> evaluator(bgc, args), d.evaluators)
end

function (d::ProcessDiagnostics)(
    state; auxiliary=(;), t=0, p=nothing, active_parameters=nothing
)
    bgc = if isnothing(p) && isnothing(active_parameters)
        d.bgc
    else
        parameterized(d.bgc, p; active_parameters)
    end
    return d(state, bgc; auxiliary, t)
end

function (d::ProcessDiagnostics)(state, bgc; auxiliary=(;), t=0)
    _process_fluxes(bgc) === _process_fluxes(d.bgc) || throw(
        ArgumentError(
            "Reuse a diagnostic evaluator with the same constructed model and active parameters.",
        ),
    )
    aux = ode_auxiliary_values(_diagnostic_auxiliary_source(d.auxiliaries, auxiliary), t)
    return _evaluate_diagnostics(d, bgc, state, aux)
end

"""
    diagnostic_trajectory(d, solution; times=solution.t, auxiliary=(;),
                          p=nothing, active_parameters=nothing)

Evaluate a selection on a saved SciML solution, or at explicitly requested
interpolation times. Returns `(times, keys, values)` with one tuple of diagnostic
values per time. For an active-parameter solve, provide the same active set and
use the solution's `prob.p` by default. Supply the same auxiliary forcing as in
the solve. Averaging and biomass weighting can be performed on the sampled values.
"""
function diagnostic_trajectory(
    d::ProcessDiagnostics,
    solution;
    times=solution.t,
    auxiliary=(;),
    p=nothing,
    active_parameters=nothing,
)
    if isnothing(p) && !isnothing(active_parameters)
        p = solution.prob.p
    end
    bgc = if isnothing(p) && isnothing(active_parameters)
        d.bgc
    else
        parameterized(d.bgc, p; active_parameters)
    end
    source = _diagnostic_auxiliary_source(d.auxiliaries, auxiliary)
    states = times === solution.t ? solution.u : map(t -> solution(t), times)
    values = map(states, times) do state, t
        return _evaluate_diagnostics(d, bgc, state, ode_auxiliary_values(source, t))
    end
    return (; times=collect(times), keys=keys(d), values)
end
