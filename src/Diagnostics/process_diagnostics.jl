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
    for entry in _process_fluxes(bgc)
        _process_matches(entry, selected_process) || continue
        local_groups = NamedTuple[]
        for flux in entry.fluxes
            i = findfirst(local_groups) do group
                return group.participants == flux.participants && group.rate === flux.rate
            end
            if isnothing(i)
                push!(
                    local_groups,
                    (;
                        process=entry.name,
                        entry.process_type,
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
    return (;
        group.process,
        group.process_type,
        group.participants,
        group.index,
        targets,
        specific_roles=roles,
    )
end

"""
    diagnostic_catalogue(bgc)

Discover the declared process names and types, realized participant tracers, routed target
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

_process_matches(entry, ::Nothing) = true
_process_matches(entry, name::Symbol) = entry.name === name
_process_matches(entry, process_type::Type) = entry.process_type <: process_type
function _process_matches(entry, filters::Tuple)
    return any(filter -> _process_matches(entry, filter), filters)
end

_resolve_tracers(bgc, ::Nothing) = nothing
function _resolve_tracers(bgc, selection)
    names = required_biogeochemical_tracers(bgc)
    groups = bgc.metadata.tracer_groups
    selected = Symbol[]
    for name in (selection isa Tuple ? selection : (selection,))
        name isa Symbol || throw(ArgumentError("Tracer selectors must be Symbols."))
        if name in names
            push!(selected, name)
        elseif hasproperty(groups, name)
            append!(selected, getproperty(groups, name))
        else
            throw(ArgumentError("Unknown tracer or tracer group :$name."))
        end
    end
    return Tuple(unique(selected))
end

function _participant_matches(group, participants)
    return all(pairs(participants)) do (role, tracer)
        return hasproperty(group.participants, role) &&
               _matches(getproperty(group.participants, role), tracer)
    end
end

"""
    process_diagnostics(bgc, solution; process=nothing, tracer=nothing, auxiliary=(;),
                        times=solution.t, ...)
    process_diagnostics(bgc; process=nothing, tracer=nothing, participants=(;),
                        quantity=isnothing(tracer) ? :flux : :tendency, normalization=nothing)

Evaluate biological process rates along a SciML solution, or construct a reusable local
evaluator with the second signature. Select processes by declared name, process type
(e.g. `Growth`, `Grazing`, `Mortality`), or a tuple of names/types. Without a tracer
selector, return gross process rates. With `tracer`, return signed contributions to the
selected concrete tracer, component, PFT or size class (or tuple thereof). Exact tracer
names take precedence, then components, PFTs and size classes. Individual contributions
are retained; sums across tracers must respect their units.

Set `quantity=:tendency` for all routed contributions. The `participants` keyword filters
realized participant roles. Normalize analytically by a participant role (or `:all`).
Selections with no matching entries raise `ArgumentError`.

For trajectories, return `(times, keys, values)` with one diagnostic tuple per sampled
state. Supply the auxiliary forcing used in the solve. For active parameters, use the
same `Runtime.parameterized` model (e.g. with `solution.prob.p`).

Evaluate a local evaluator `d` as `d(state; auxiliary=(;), t=0)` with named or ordered
tracer values and auxiliary scalars or time functions; `keys(d)` identifies the entries.
Use `d(state, current_bgc; auxiliary, t)` to reuse the selection with a parameterized
wrapper of the same model.
"""
function process_diagnostics(
    bgc;
    process=nothing,
    participants::NamedTuple=(;),
    tracer=nothing,
    quantity=isnothing(tracer) ? :flux : :tendency,
    normalization=nothing,
)
    quantity in (:flux, :tendency) ||
        throw(ArgumentError("Unknown diagnostic quantity :$quantity."))
    routed = quantity === :tendency
    isnothing(tracer) ||
        routed ||
        throw(ArgumentError("A tracer filter requires quantity=:tendency."))
    targets_filter = _resolve_tracers(bgc, tracer)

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
                _matches(target, targets_filter) || continue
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

function process_diagnostics(bgc, solution; times=solution.t, auxiliary=(;), selection...)
    d = process_diagnostics(bgc; selection...)
    source = _diagnostic_auxiliary_source(d.auxiliaries, auxiliary)
    states = times === solution.t ? solution.u : map(t -> solution(t), times)
    values = map(states, times) do state, t
        return _evaluate_diagnostics(d, bgc, state, ode_auxiliary_values(source, t))
    end
    return (; times=collect(times), keys=keys(d), values)
end
