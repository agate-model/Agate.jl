using SciMLBase: ODEFunction, ODEProblem
using SymbolicIndexingInterface: SymbolCache

using ..Processes: ExcludedLinks, excluded_slots

# A remade problem can supply a new p without calling ode_problem again.
# Only selected entries corresponding to omitted links need a runtime check.
function _excluded_link_slots(bgc, active)
    isnothing(active) && return ()
    selection = _runtime_selection(active).map
    slots = Int[]
    for links in get(bgc.metadata, :parameter_constraints, ())
        links isa ExcludedLinks || continue
        append!(slots, excluded_slots(links, selection))
    end
    return isempty(slots) ? () : slots
end

"""
    ode_problem(bgc, initial_conditions, tspan; p=nothing, active_parameters=nothing,
                auxiliary=(;), coordinates=(0, 0, 0), diagnostics=(),
                fixed_tracers=())

Return an ODEProblem that evaluates an Agate BGC in a well-mixed box.
`initial_conditions` may be a NamedTuple of tracer concentrations in any order,
or a one-based vector in runtime tracer order. Named inputs must contain exactly the model's
tracer names. Their numeric values are promoted to a common element type.
`tspan` may be a final time (starting at zero) or a `(start, stop)` tuple.
`auxiliary` provides constant or time-dependent forcing. Pass tracer symbols as
`fixed_tracers=(:N,)` to hold their concentrations at their initial values
while other tracers evolve. Biological process rates and diagnostics are
unchanged; the zeroed net tendencies imply compensating external fluxes.
Pass the selection from `active_parameters` and the realized runtime vector `p`.
Use `realize_parameters` when selected inputs require realization. Runtime
parameter vectors must use one-based indexing, including when remaking the problem.

Pass diagnostic selectors or a prepared [`biogeochemical_diagnostics`](@ref Agate.Diagnostics.biogeochemical_diagnostics)
evaluator as `diagnostics`. Cumulative integrals of the selected rates are appended
in diagnostic key order, start at zero and participate in solver error control.
This supports differentiable integral objectives. The default `diagnostics=()`
retains the prognostic-only ODE. Use the underlying Agate runtime for NPD coupling.
For `remake(prob; u0=...)`, provide the full augmented state; construct a new
problem to reset the integrals.

Index the solution by tracer name, e.g. `sol[:P_1, :]`, or by diagnostic key,
e.g. `sol[:NPP_P_1, :]` for cumulative production. These names must be distinct.

See [Onyx in a SciML box model](@ref sciml_box_model_example) for a complete example.
"""
function ode_problem(
    bgc,
    u0,
    tspan;
    p=nothing,
    active_parameters=nothing,
    auxiliary=(;),
    coordinates=(0, 0, 0),
    diagnostics=(),
    fixed_tracers=(),
)
    @nospecialize fixed_tracers
    active_map = _validated_active_map(bgc, p, active_parameters)
    excluded = _excluded_link_slots(bgc, active_parameters)

    aux_names = required_biogeochemical_auxiliary_fields(bgc)
    aux_source = ode_auxiliary_source(aux_names, auxiliary)
    tracer_names = required_biogeochemical_tracers(bgc)
    Base.require_one_based_indexing(u0)
    length(u0) == length(tracer_names) || throw(
        ArgumentError(
            "`u0` has length $(length(u0)); expected $(length(tracer_names)) values for tracers $(tracer_names).",
        ),
    )

    # Keep the RHS type independent of the number of fixed tracers.
    fixed_indices = Int[]
    for name in fixed_tracers
        i = findfirst(==(name), tracer_names)
        isnothing(i) && throw(
            ArgumentError(
                "Unknown fixed tracer $(repr(name)); available tracers: $(tracer_names).",
            ),
        )
        push!(fixed_indices, i)
    end
    tracer_plan = prepare_ode_tracers(bgc, tracer_names)
    selected_diagnostics = prepare_ode_diagnostics(bgc, diagnostics)
    initial_state = diagnostic_initial_state(u0, selected_diagnostics)

    # Keep the solver closure small. It only reads the model and its diagnostic metadata.
    model_ref = Ref(_runtime_bgc(bgc))

    function rhs!(du, u, runtime_values, t)
        for i in excluded
            iszero(runtime_values[i]) ||
                throw(ArgumentError("reconstruct the model to add an omitted grazing link"))
        end
        runtime_bgc = model_ref[]
        model = if isempty(active_map)
            runtime_bgc
        else
            parameters = ActiveParameters(runtime_bgc.parameters, runtime_values, active_map)
            ParameterizedBGC(runtime_bgc, parameters)
        end
        aux_values = ode_auxiliary_values(aux_source, t)
        ode_tendencies!(
            du, model, tracer_plan, coordinates, u, aux_values, t, selected_diagnostics
        )
        zero_fixed_tendencies!(du, fixed_indices)
        return nothing
    end

    state_names = [tracer_names..., keys(selected_diagnostics)...]
    allunique(state_names) ||
        throw(ArgumentError("Tracer and diagnostic names must be distinct."))
    f = ODEFunction(rhs!; sys=SymbolCache(state_names))
    return if p === nothing
        ODEProblem(f, initial_state, tspan)
    else
        ODEProblem(f, initial_state, tspan, p)
    end
end

function ode_problem(bgc, initial_conditions::NamedTuple, tspan; kwargs...)
    tracers = required_biogeochemical_tracers(bgc)
    names = keys(initial_conditions)
    missing = filter(name -> !(name in names), tracers)
    unexpected = filter(name -> !(name in tracers), names)
    (isempty(missing) && isempty(unexpected)) || throw(
        ArgumentError(
            "`initial_conditions` missing tracers $(missing); unexpected tracers $(unexpected).",
        ),
    )
    u0 = collect(promote((initial_conditions[name] for name in tracers)...))
    return ode_problem(bgc, u0, tspan; kwargs...)
end

@inline function zero_fixed_tendencies!(du, indices)
    for i in indices
        du[i] = zero(du[i])
    end
    return nothing
end

# The disabled path specializes on the empty tuple. No diagnostic state or rate
# evaluation is allocated or executed in that case.
prepare_ode_diagnostics(bgc, ::Tuple{}) = ()
function prepare_ode_diagnostics(bgc, diagnostics)
    return throw(ArgumentError("Invalid diagnostic selection."))
end
diagnostic_initial_state(u0, ::Tuple{}) = u0
diagnostic_initial_state(u0, diagnostics) = vcat(u0, zeros(eltype(u0), length(diagnostics)))

@inline function ode_tendencies!(
    du, bgc, tracer_plan, coordinates, u, aux_values, t, diagnostics
)
    expected = length(tracer_plan) + length(diagnostics)
    length(u) == length(du) == expected ||
        throw(DimensionMismatch("Expected $expected ODE state values."))

    # Only the tracer prefix of the state enters the equations and diagnostics.
    state = ntuple(i -> u[i], Val(length(tracer_plan)))
    # Avoid copying the parameterized model across the call to the generated equations.
    @inline ode_tracer_tendencies!(du, bgc, tracer_plan, state, aux_values, coordinates, t)

    diagnostics === () && return nothing
    rates = values(diagnostics(bgc, state, aux_values))
    return ode_diagnostic_tendencies!(du, rates, length(tracer_plan) + 1)
end

@inline ode_diagnostic_tendencies!(du, ::Tuple{}, n) = nothing
@inline function ode_diagnostic_tendencies!(du, rates::Tuple, n)
    du[n] = first(rates)
    return ode_diagnostic_tendencies!(du, Base.tail(rates), n + 1)
end

# Models without a shared rate plan retain their individual tracer equations.
prepare_ode_tracers(bgc, names) = map(Val, names)

@inline function ode_tracer_tendencies!(
    du, bgc, tracer_tags::Tuple, state, aux_values, coordinates, t
)
    x, y, z = coordinates
    args = (x, y, z, t, state..., aux_values...)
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
        applicable(value, t) ? value(t) : value
    end
end
