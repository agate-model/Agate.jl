using ..Processes: ExcludedLinks, _parameter_lookup

"""Setup-time context shared by process lowering and static tendency compilation.

Lowering closures share the context by reference to avoid copying the full definition,
layout and parameter plan. Constant fields prevent reassignment.
"""
mutable struct CompileContext{
    Definition<:CanonicalModelDefinition,Layout<:ModelLayout,Plan<:ParameterPlan
}
    const definition::Definition
    const layout::Layout
    const plan::Plan
    const parameters::Union{Nothing,NamedTuple}
    const prior_parameters::Union{Nothing,NamedTuple}
    const excluded_links::Vector{ExcludedLinks}
end

function CompileContext(definition, layout, plan, parameters=nothing, prior=parameters)
    return CompileContext(definition, layout, plan, parameters, prior, ExcludedLinks[])
end

"""
    process_rate_specs(named::CanonicalProcess, context::CompileContext)

Lower one canonical process to a tuple of [`RateSpec`](@ref Agate.Compilation.RateSpec)
records, one per realized biological rate. Custom processes may extend this hook
through `CanonicalProcess{Process}` for their concrete process type. Use
`process_parameter_operands` to obtain process-owned parameter operands.
"""
function process_rate_specs(named::CanonicalProcess, context::CompileContext)
    return throw(
        ArgumentError(
            "no compiler lowering is defined for process type $(typeof(named.process))"
        ),
    )
end

"""
    RateSpec(rate, participants, routes)

One realized biological rate and its tracer contributions. `participants` is a
named tuple of realized tracer identities (or `(;)` if there are no named roles).
`routes` is an ordered tuple of `target => weight` pairs, with concrete tracer
symbols and compiled signed weights. For example, a grazing event groups its
prey withdrawal, consumer assimilation and product release in one record.
Repeated targets and independent rate records retain separate contributions.
"""
struct RateSpec{Rate,Participants<:NamedTuple,Routes<:Tuple}
    rate::Rate
    participants::Participants
    routes::Routes
end

@inline _axis_position(entity::Symbol, component::Symbol, component_index::Int) =
    (; entity, component, component_index)

"""Realize participant states or components to concrete tracers and ecological positions."""
function _realize_participants(items::Tuple, layout::ModelLayout)
    participants = Any[]
    for item in items
        is_state_reference = item isa PlanktonStateRef
        component = is_state_reference ? item.plankton : item
        tracers = if is_state_reference
            state_tracers(layout, item)
        else
            component_tracers(layout, item)
        end
        entities = component_entities(layout, component)
        length(tracers) == length(entities) || throw(
            ArgumentError(
                "participant $item must realize exactly one tracer per realized entity"
            ),
        )
        for component_index in eachindex(entities)
            position = _axis_position(entities[component_index], component, component_index)
            push!(
                participants,
                (; tracer=tracers[component_index], component, component_index, position),
            )
        end
    end
    return Tuple(participants)
end

"""Resolve one tracer or auxiliary identity to its final positional runtime input."""
function input_operand(layout::ModelLayout, identity::Symbol)
    hasproperty(layout.input_indices, identity) ||
        throw(ArgumentError("unknown realized tracer or auxiliary input :$identity"))
    return InputOp{getproperty(layout.input_indices, identity)}()
end

"""Resolve a parameter binding to an operand using the realized entity positions."""
function parameter_operand(
    binding::ParameterBinding, plan::ParameterPlan, axis_positions::NamedTuple=NamedTuple()
)
    indices = parameter_storage_indices(plan, binding, axis_positions)
    return ParameterOp{binding.parameter,indices}()
end

"""Resolve one dense canonical binding reference to its static runtime parameter operand."""
function parameter_operand(
    ref::Int, context::CompileContext, axis_positions::NamedTuple=NamedTuple()
)
    binding = context.definition.parameter_bindings[ref]
    return parameter_operand(binding, context.plan, axis_positions)
end

"""Return compiled operands keyed by the local requirement names of a custom process.

Use this method for unqualified process requirements. It resolves the canonical
binding references before passing the operands to the custom rate implementation.
"""
function process_parameter_operands(
    named::CanonicalProcess,
    context::CompileContext,
    axis_positions::NamedTuple=NamedTuple(),
)
    refs = named.binding_refs.process
    all(ref -> ref isa Int, values(refs)) || throw(
        ArgumentError(
            "process :$(process_id(named)) has qualifier-specific parameter requirements; custom lowering must resolve its semantic facts explicitly",
        ),
    )
    names = keys(refs)
    return NamedTuple{names}(
        Tuple(parameter_operand(ref, context, axis_positions) for ref in values(refs))
    )
end

# One selected group of process requirements, in declaration order.
function _qualified_rate(named, context, positions, refs, tracers)
    inputs = map(tracer -> input_operand(context.layout, tracer), tracers)
    parameters = map(ref -> parameter_operand(ref, context, positions), values(refs))
    return RateOp(
        formulation(named),
        (inputs..., parameters...);
        factors=_factor_ops(context, named, positions),
    )
end

function _scalar_component_target(layout::ModelLayout, component::Symbol)
    tracers = getproperty(layout.component_tracers, component)
    length(tracers) == 1 || throw(
        ArgumentError(
            "component :$component must realize exactly one tracer; got $(length(tracers))",
        ),
    )
    return only(tracers)
end

# Diagnostics follow first encounter order. Equations use the declared tracer order.
flux_groups() = (; targets=Symbol[], terms=Dict{Symbol,Vector{FluxTerm}}())

function add_flux!(groups, target, rate, weight)
    # Group by target without compiling this insertion for every operand index.
    @nospecialize rate weight
    terms = get!(groups.terms, target) do
        push!(groups.targets, target)
        return FluxTerm[]
    end
    push!(terms, FluxTerm(rate, weight))
    return nothing
end

function grouped_terms(groups, targets=Tuple(groups.targets))
    terms = map(targets) do target
        return Tuple(get(groups.terms, target, ()))
    end
    return NamedTuple{targets}(terms)
end

# Resolve the target once. Read current parameters on each explicit application.
function _compile_adjustment(named, context)
    target = only(_realize_participants((named.process.target,), context.layout))
    index = getproperty(context.layout.input_indices, target.tracer)
    law = formulation(named)
    parameters = values(
        process_parameter_operands(named, context, (target=target.position,))
    )
    return function adjust!(state, bgc)
        current = state[index]
        args = operand_values(parameters, bgc, ())
        state[index] = adjusted_value(law, current, args...)
        return state[index] - current
    end
end

"""Keep explicit state changes separate from the continuous rate and diagnostic plans."""
function model_process_specs(context::CompileContext)
    rates = NamedTuple[]
    adjustments = Pair{Symbol,Any}[]
    for named in values(context.definition.processes)
        name = process_id(named)
        if named.process isa StateAdjustment
            push!(adjustments, name => _compile_adjustment(named, context))
        else
            push!(
                rates,
                (;
                    name,
                    process_type=typeof(named.process),
                    factor_definitions=factors(named),
                    rate_specs=process_rate_specs(named, context),
                ),
            )
        end
    end
    return rates, (; adjustments...)
end

"""Compile realized process rates into one static equation per requested concrete tracer."""
function compile_model_tendencies(processes::AbstractVector; target_order::Tuple)
    groups = flux_groups()
    for process in processes
        specs = process.rate_specs
        if !(specs isa Tuple)
            for spec in specs, (target, weight) in spec.routes
                add_flux!(groups, target, spec.rate, weight)
            end
            continue
        end

        # Avoid specializing tuple iteration on every combination of rates and weights.
        for i in 1:nfields(specs)
            spec = getfield(specs, i)
            rate = getfield(spec, :rate)
            routes = getfield(spec, :routes)
            for j in 1:nfields(routes)
                route = getfield(routes, j)
                add_flux!(groups, getfield(route, 1), rate, getfield(route, 2))
            end
        end
    end
    unknown = Tuple(setdiff(groups.targets, target_order))
    isempty(unknown) || throw(
        ArgumentError(
            "process lowering produced fluxes for unrealized targets $unknown; " *
            "targets must be concrete tracers in the realized layout",
        ),
    )
    return map(grouped_terms(groups, target_order)) do terms
        return isempty(terms) ? StaticZeroEquation() : StaticFluxEquation(terms)
    end
end
