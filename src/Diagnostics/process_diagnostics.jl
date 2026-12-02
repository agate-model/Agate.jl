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
                        index=length(local_groups) + 1,
                    ),
                )
            else
                push!(local_groups[i].fluxes, flux)
            end
        end
        append!(groups, local_groups)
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

struct ProcessDiagnostics{BGC,Keys,Terms,Tracers,Auxiliaries}
    bgc::BGC
    labels::Keys
    terms::Terms
    tracers::Tracers
    auxiliaries::Auxiliaries
end

Base.keys(d::ProcessDiagnostics) = d.labels

_matches(value, filter::Nothing) = true
_matches(value, filter::Symbol) = value === filter
_matches(value, filter::Tuple) = value in filter

function _participant_matches(group, participants)
    return all(pairs(participants)) do (role, tracer)
        return hasproperty(group.participants, role) &&
               _matches(getproperty(group.participants, role), tracer)
    end
end

"""
    process_diagnostics(bgc; process=nothing, participants=(;), tracer=nothing,
                        quantity=:flux, normalization=nothing)

Select gross `:flux` or signed `:tendency` (optionally filtered by target `tracer`).
Filter by declared process name and realized participant roles, using a symbol or
tuple of symbols. Normalize analytically by a participant role (or `:all` for all
supported roles). A selection with no matching entries raises `ArgumentError`.
`keys(d)` identifies the returned tuple entries.

Evaluate `d(state; auxiliary=(;), t=0)` with named or ordered tracer values
and auxiliary scalars or time functions. Use `d(state, current_bgc; auxiliary, t)` to
reuse the selection with a `Runtime.parameterized` wrapper of the same model.
"""
function process_diagnostics(
    bgc;
    process=nothing,
    participants::NamedTuple=(;),
    tracer=nothing,
    quantity=:flux,
    normalization=nothing,
)
    quantity in (:flux, :tendency) ||
        throw(ArgumentError("Unknown diagnostic quantity :$quantity."))
    routed = quantity === :tendency
    isnothing(tracer) ||
        routed ||
        throw(ArgumentError("A tracer filter requires quantity=:tendency."))

    labels = NamedTuple[]
    selected_terms = Any[]
    for group in _diagnostic_groups(bgc; selected_process=process)
        _participant_matches(group, participants) || continue
        description = _diagnostic_description(group)
        roles = isnothing(normalization) ? (nothing,) : description.specific_roles
        targets = routed ? description.targets : (nothing,)
        for role in roles
            normalization === :all || _matches(role, normalization) || continue
            rate = isnothing(role) ? group.rate : SpecificRate(role, group.rate)
            normalizer = isnothing(role) ? nothing : getproperty(group.participants, role)
            for target in targets
                _matches(target, tracer) || continue
                terms = if routed
                    Tuple(
                        FluxTerm(rate, flux.weight) for
                        flux in group.fluxes if flux.target === target
                    )
                else
                    (FluxTerm(rate, Weight{1}()),)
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
                push!(selected_terms, terms)
            end
        end
    end
    isempty(selected_terms) &&
        throw(ArgumentError("No process diagnostics match the selection."))
    return ProcessDiagnostics(
        bgc,
        Tuple(labels),
        Tuple(selected_terms),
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

function _diagnostic_source(d, bgc, auxiliary)
    _process_fluxes(bgc) === _process_fluxes(d.bgc) || throw(
        ArgumentError(
            "Reuse a diagnostic evaluator with the same constructed model and active parameters.",
        ),
    )
    return _diagnostic_auxiliary_source(d.auxiliaries, auxiliary)
end

@inline _diagnostic_auxiliary_source(::Val{Names}, auxiliary) where {Names} =
    ode_auxiliary_source(Names, auxiliary)

@inline function _evaluate_diagnostics(d, bgc, state, aux)
    args = (_diagnostic_inputs(d.tracers, state)..., aux...)
    return map(terms -> _sum_fluxes(terms, bgc, args), d.terms)
end

function (d::ProcessDiagnostics)(state, bgc=d.bgc; auxiliary=(;), t=0)
    source = _diagnostic_source(d, bgc, auxiliary)
    return _evaluate_diagnostics(d, bgc, state, ode_auxiliary_values(source, t))
end

"""
    diagnostic_trajectory(d, solution, bgc=d.bgc; times=solution.t, auxiliary=(;))

Return `(times, keys, values)` with one diagnostic tuple per saved or interpolated
SciML state. For active parameters, pass the same parameterized model used in the
solve (e.g. `parameterized(bgc, solution.prob.p; active_parameters)`) and the same
auxiliary forcing.
"""
function diagnostic_trajectory(
    d::ProcessDiagnostics, solution, bgc=d.bgc; times=solution.t, auxiliary=(;)
)
    source = _diagnostic_source(d, bgc, auxiliary)
    states = times === solution.t ? solution.u : map(t -> solution(t), times)
    values = map(states, times) do state, t
        return _evaluate_diagnostics(d, bgc, state, ode_auxiliary_values(source, t))
    end
    return (; times=collect(times), keys=keys(d), values)
end
