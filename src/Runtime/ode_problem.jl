using SciMLBase: ODEProblem

"""Return an ODEProblem that evaluates an Agate BGC in a well-mixed box.

Active parameter vectors must use one-based indexing, including when remaking the problem.
"""
function ode_problem(
    bgc,
    u0,
    tspan;
    p=nothing,
    active_parameters=nothing,
    auxiliary=(;),
    coordinates=(0, 0, 0),
)
    validate_active_parameters(bgc, p, active_parameters)
    active_map = active_parameters === nothing ? (;) : active_parameters.static_map

    aux_names = required_biogeochemical_auxiliary_fields(bgc)
    aux_source = ode_auxiliary_source(aux_names, auxiliary)
    tracer_names = required_biogeochemical_tracers(bgc)
    length(u0) == length(tracer_names) || throw(
        ArgumentError(
            "`u0` has length $(length(u0)); expected $(length(tracer_names)) values for tracers $(tracer_names).",
        ),
    )

    tracer_tags = map(Val, tracer_names)

    if isempty(active_map)
        parameterized_bgc = ParameterizedBGC(bgc, bgc.parameters)

        rhs! = function (du, u, parameters_vector, t)
            aux_values = ode_auxiliary_values(aux_source, t)
            ode_tendencies!(
                du, parameterized_bgc, tracer_tags, coordinates, u, aux_values, t
            )
            return nothing
        end
    else
        rhs! = function (du, u, parameters_vector, t)
            parameters = ActiveParameters(bgc.parameters, parameters_vector, active_map)
            parameterized_bgc = ParameterizedBGC(bgc, parameters)
            aux_values = ode_auxiliary_values(aux_source, t)
            ode_tendencies!(
                du, parameterized_bgc, tracer_tags, coordinates, u, aux_values, t
            )
            return nothing
        end
    end

    return p === nothing ? ODEProblem(rhs!, u0, tspan) : ODEProblem(rhs!, u0, tspan, p)
end

@inline function ode_tendencies!(du, bgc, tracer_tags, coordinates, u, aux_values, t)
    x, y, z = coordinates
    args = (x, y, z, t, u..., aux_values...)
    return ode_tracer_tendencies!(du, bgc, tracer_tags, 1, args)
end

@inline ode_tracer_tendencies!(du, bgc, ::Tuple{}, n, args) = nothing

# Traverse the concrete Val types rather than constructing them inside the AD path.
@inline function ode_tracer_tendencies!(
    du, bgc, tracer_tags::Tuple{V,Vararg{Any,N}}, n, args
) where {V<:Val,N}
    du[n] = evaluate_tendency(bgc, first(tracer_tags), args...)
    return ode_tracer_tendencies!(du, bgc, Base.tail(tracer_tags), n + 1, args)
end

struct ODEAuxiliarySource{Values}
    values::Values
end

function ode_auxiliary_source(aux_names, auxiliary::NamedTuple)
    values = map(aux_names) do name
        hasproperty(auxiliary, name) ||
            throw(ArgumentError("Missing auxiliary value :$name."))
        return getproperty(auxiliary, name)
    end
    return ODEAuxiliarySource(values)
end

@inline function ode_auxiliary_values(source::ODEAuxiliarySource, t)
    return map(source.values) do value
        value isa Function ? value(t) : value
    end
end
