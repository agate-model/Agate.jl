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
                        factor_definitions=entry.factor_definitions,
                        fluxes=Any[flux],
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

_matches(value, filter::Nothing) = true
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

@inline function _diagnostic_inputs(::Val{Names}, state::NamedTuple) where {Names}
    return values(NamedTuple{Names}(state))
end
@inline function _diagnostic_inputs(::Val{Names}, state) where {Names}
    length(state) == length(Names) ||
        throw(DimensionMismatch("Expected $(length(Names)) tracer values."))
    state isa AbstractArray && Base.require_one_based_indexing(state)
    return ntuple(i -> state[i], Val(length(Names)))
end

@inline function _evaluate_diagnostics(d, bgc, state, aux)
    args = (_diagnostic_inputs(d.tracers, state)..., aux...)
    return map(terms -> _sum_fluxes(terms, bgc, args), d.terms)
end

function _trajectory_values(d, bgc, times, states, auxiliary)
    source = ode_auxiliary_source(d.auxiliaries, auxiliary)
    values = map(states, times) do state, t
        return _evaluate_diagnostics(d, bgc, state, ode_auxiliary_values(source, t))
    end
    return (; times=collect(times), keys=d.labels, values)
end

_solution_states(solution, times) = times == solution.t ? solution.u : map(solution, times)
