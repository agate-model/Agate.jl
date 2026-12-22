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

# Emit one local per event, leaving the scientific calculations to the original
# rate and weight operators. Locals belong to a single call, including during AD.
@generated function ode_tracer_tendencies!(
    du, bgc, ::BoxTracers{Indices}, state, aux_values, coordinates, t
) where {Indices}
    # Concatenating long tuples at runtime allocates on large boxes.
    inputs = [:(state[$i]) for i in eachindex(Indices)]
    append!(inputs, [:(aux_values[$i]) for i in 1:fieldcount(aux_values)])
    body = Expr(:block, :(args = ($(inputs...),)))
    rates = Dict{Int,Symbol}()
    for (i, indices) in enumerate(Indices)
        fluxes = Expr[]
        for (j, index) in enumerate(indices)
            term = :(bgc.equations[$i].terms[$j])
            if !haskey(rates, index)
                rates[index] = gensym(:rate)
                push!(body.args, :($(rates[index]) = $term.rate(bgc, args)))
            end
            push!(fluxes, :(apply_weight($term.weight, bgc, args, $(rates[index]))))
        end
        # Preserve the right-associated sum in _sum_fluxes, including repeated targets.
        total =
            isempty(fluxes) ? :(zero(first(state))) : foldr((a, b) -> :($a + $b), fluxes)
        push!(body.args, :(du[$i] = $total))
    end
    push!(body.args, :(return nothing))
    return body
end
