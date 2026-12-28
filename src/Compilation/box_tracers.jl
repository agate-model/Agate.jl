import ..Runtime: ode_tracer_tendencies!

# Each entry gives the event indices for one tracer's ordered flux terms.
struct BoxTracers{Indices} end

Base.length(::BoxTracers{Indices}) where {Indices} = length(Indices)

# Walk the same routes as compile_model_tendencies, only when preparing a box.
# Direct field access avoids specializing tuple iteration and property access
# on every distinct combination of operands and indices.
function box_tracers(processes::AbstractVector, equations::NamedTuple)
    names = keys(equations)
    groups = Dict(name => Int[] for name in names)
    index = 0
    for process in processes
        specs = process.rate_specs
        specs isa Tuple || return map(Val, names)
        for i in 1:nfields(specs)
            # Identical records are independent events. Only their own routes share a rate.
            index += 1
            spec = getfield(specs, i)
            routes = getfield(spec, :routes)
            for j in 1:nfields(routes)
                route = getfield(routes, j)
                target = getfield(route, 1)
                indices = get(groups, target, nothing)
                isnothing(indices) && return map(Val, names)

                # Retain per-tracer evaluation if records and equations no longer agree.
                equation = getfield(equations, target)
                equation isa StaticFluxEquation || return map(Val, names)
                terms = getfield(equation, :terms)
                k = length(indices) + 1
                k <= nfields(terms) || return map(Val, names)
                term = getfield(terms, k)
                getfield(term, :rate) === getfield(spec, :rate) || return map(Val, names)
                push!(indices, index)
            end
        end
    end
    for name in names
        equation = getfield(equations, name)
        if isempty(groups[name])
            equation isa StaticZeroEquation || return map(Val, names)
        else
            length(groups[name]) == nfields(getfield(equation, :terms)) ||
                return map(Val, names)
        end
    end
    return BoxTracers{Tuple(Tuple(groups[name]) for name in names)}()
end

# Singleton types identify the ordered inputs and parameter slots. Only share
# known factors with direct reads, since custom formulations need not be pure.
function _is_static_sum(T)
    T <: ProductPowerSumOp && Base.issingletontype(T) || return false
    weight = Union{ParameterOp,QuotientOp{<:ParameterOp,<:ParameterOp}}
    return fieldtype(T, :values) <: Tuple{Vararg{InputOp}} &&
           fieldtype(T, :weights) <: Tuple{Vararg{weight}}
end

function _is_shared_factor(T)
    inputs = Tuple{InputOp,ParameterOp,ParameterOp}
    return T <: FactorOp{<:Union{Q10,Exponential},<:inputs} && Base.issingletontype(T)
end

# Bind at the first use so the process rate and its factors run in their original order.
function _shared_expression!(locals, op, value)
    haskey(locals, op) && return locals[op]
    name = gensym(:shared)
    locals[op] = name
    return Expr(:block, :($name = $value))
end

function _rate_expression!(body, locals, term, rate_type)
    rate_type <: RateOp || return :($term.rate(bgc, args))
    operands = fieldtypes(fieldtype(rate_type, :operands))
    factors = fieldtypes(fieldtype(rate_type, :factors))
    share_factors = any(_is_shared_factor, factors)
    share_factors || any(_is_static_sum, operands) || return :($term.rate(bgc, args))
    rate = gensym(:op)
    push!(body.args, :($rate = $term.rate))
    values = map(eachindex(operands)) do i
        op = operands[i]
        value = :(operand_value($rate.operands[$i], bgc, args))
        return _is_static_sum(op) ? _shared_expression!(locals, op, value) : value
    end
    if !share_factors
        return :(_rate_value($rate.formulation, $rate.factors, bgc, args, ($(values...),)))
    end
    result = :(process_rate($rate.formulation, $(values...)))
    for (i, factor) in enumerate(factors)
        value = :(($rate.factors[$i])(bgc, args))
        if _is_shared_factor(factor)
            value = _shared_expression!(locals, factor, value)
        end
        result = :(apply_rate_factor($result, $value))
    end
    return result
end

function _has_repeated_operand(terms)
    fieldcount(terms) > 1 && terms <: Tuple{Vararg{FluxTerm{<:RateOp}}} || return false
    seen = Set{DataType}()
    for term in fieldtypes(terms)
        rate = fieldtype(term, :rate)
        for (field, eligible) in
            ((:operands, _is_static_sum), (:factors, _is_shared_factor))
            for op in fieldtypes(fieldtype(rate, field))
                eligible(op) || continue
                op in seen && return true
                push!(seen, op)
            end
        end
    end
    return false
end

_flux_sum(fluxes) = foldr((a, b) -> :($a + $b), fluxes)

# One tracer at one cell and stage. Only operands are shared across terms.
@generated function _tracer_tendency(terms::Tuple, bgc, args)
    _has_repeated_operand(terms) || return :(_sum_fluxes(terms, bgc, args))
    body = Expr(:block)
    locals = Dict{DataType,Symbol}()
    fluxes = Expr[]
    for (i, T) in enumerate(fieldtypes(terms))
        term = :(terms[$i])
        rate = _rate_expression!(body, locals, term, fieldtype(T, :rate))
        push!(fluxes, :(apply_weight($term.weight, bgc, args, $rate)))
    end
    push!(body.args, _flux_sum(fluxes))
    return body
end

@inline function ode_tracer_tendencies!(
    du, bgc, plan::BoxTracers, state, aux_values, coordinates, t
)
    # Pass the equation type through wrappers without copying the model into a new call.
    return @inline _box_tendencies!(du, bgc, plan, state, aux_values, typeof(bgc.equations))
end

# Emit one local per event, leaving the scientific calculations to the original
# rate and weight operators. Locals belong to a single call, including during AD.
@generated function _box_tendencies!(
    du, bgc, ::BoxTracers{Indices}, state, aux_values, ::Type{Equations}
) where {Indices,Equations}
    # Concatenating long tuples at runtime allocates on large boxes.
    inputs = [:(state[$i]) for i in eachindex(Indices)]
    append!(inputs, [:(aux_values[$i]) for i in 1:fieldcount(aux_values)])
    body = Expr(:block, :(args = ($(inputs...),)))
    rates = Dict{Int,Symbol}()
    locals = Dict{DataType,Symbol}()
    for (i, indices) in enumerate(Indices)
        fluxes = Expr[]
        for (j, index) in enumerate(indices)
            term = :(bgc.equations[$i].terms[$j])
            if !haskey(rates, index)
                terms = fieldtype(fieldtype(Equations, i), :terms)
                rate_type = fieldtype(fieldtype(terms, j), :rate)
                value = _rate_expression!(body, locals, term, rate_type)
                rates[index] = gensym(:rate)
                push!(body.args, :($(rates[index]) = $value))
            end
            push!(fluxes, :(apply_weight($term.weight, bgc, args, $(rates[index]))))
        end
        # Preserve the right-associated sum in _sum_fluxes, including repeated targets.
        total = isempty(fluxes) ? :(zero(first(state))) : _flux_sum(fluxes)
        push!(body.args, :(du[$i] = $total))
    end
    push!(body.args, :(return nothing))
    return body
end
