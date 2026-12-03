# All name resolution and selection occurs on the host. The selected evaluator
# contains only concrete callables, using the same operands as the tendencies.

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

_resolve_tracers(bgc, ::Nothing) = nothing
function _resolve_tracers(bgc, selection)
    names = required_biogeochemical_tracers(bgc)
    groups = bgc.metadata.diagnostic_groups
    selected = Symbol[]
    for name in (selection isa Union{Tuple,AbstractVector} ? selection : (selection,))
        name isa Symbol || throw(ArgumentError("Tracer selectors must be Symbols."))
        if name in names
            push!(selected, name)
        else
            matches = Tuple(group[name] for group in groups if hasproperty(group, name))
            isempty(matches) &&
                throw(ArgumentError("Unknown tracer or tracer group :$name."))
            all(group -> Set(group) == Set(first(matches)), matches) || throw(
                ArgumentError(
                    "Ambiguous tracer group :$name; select explicit realized tracers."
                ),
            )
            append!(selected, first(matches))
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
    length(aux) == length(d.auxiliaries) ||
        throw(DimensionMismatch("Expected $(length(d.auxiliaries)) auxiliary values."))
    args = (_diagnostic_inputs(d.tracers, state)..., aux...)
    return map(terms -> _sum_fluxes(terms, bgc, args), d.terms)
end
