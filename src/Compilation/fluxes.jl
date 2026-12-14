"""Setup-time context shared by process lowering and static tendency compilation."""
struct CompileContext{
    Definition<:CanonicalModelDefinition,Layout<:ModelLayout,Plan<:ParameterPlan
}
    definition::Definition
    layout::Layout
    plan::Plan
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
    naxes = length(binding.axes)
    indices = ntuple(naxes) do dimension
        axis = binding.axes[dimension]
        hasproperty(axis_positions, axis) || throw(
            ArgumentError(
                "parameter :$(binding.parameter) axis :$axis has no realized runtime position",
            ),
        )
        position = getproperty(axis_positions, axis)
        return parameter_storage_index(plan, binding.parameter, dimension, position.entity)
    end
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

function _scalar_component_target(layout::ModelLayout, component::Symbol)
    tracers = getproperty(layout.component_tracers, component)
    length(tracers) == 1 || throw(
        ArgumentError(
            "component :$component must realize exactly one tracer; got $(length(tracers))",
        ),
    )
    return only(tracers)
end

function _target_order(fluxes::Tuple)
    targets = Symbol[]
    for flux in fluxes
        target = first(flux)
        target in targets || push!(targets, target)
    end
    return Tuple(targets)
end

"""Group targeted runtime flux terms (`target => FluxTerm`) by concrete tracer."""
function group_fluxes(fluxes::Tuple; target_order=nothing)
    targets = isnothing(target_order) ? _target_order(fluxes) : Tuple(target_order)
    if !isnothing(target_order)
        unknown = Tuple(target for target in _target_order(fluxes) if !(target in targets))
        isempty(unknown) || throw(
            ArgumentError(
                "process lowering produced fluxes for unrealized targets $unknown; " *
                "targets must be concrete tracers in the realized layout",
            ),
        )
    end
    grouped = ntuple(length(targets)) do i
        target = targets[i]
        return Tuple(last(flux) for flux in fluxes if first(flux) === target)
    end
    return NamedTuple{targets}(grouped)
end

"""Wrap one tracer's compiled terms in a concrete runtime equation."""
function compile_tendency(terms::Tuple)
    return isempty(terms) ? StaticZeroEquation() : StaticFluxEquation(terms)
end

"""Compile each grouped target flux tuple into a concrete tracer equation."""
compile_tendencies(grouped::NamedTuple) = map(compile_tendency, grouped)

"""Group rate specifications by process, retaining its name, type and factors on the host."""
function model_rate_specs_by_process(context::CompileContext)
    return NamedTuple[
        (;
            name=process_id(named),
            process_type=typeof(named.process),
            factor_definitions=factors(named),
            rate_specs=process_rate_specs(named, context),
        ) for named in values(context.definition.processes)
    ]
end

function model_fluxes(processes::AbstractVector)
    fluxes = Pair[]
    for process in processes, spec in process.rate_specs, (target, weight) in spec.routes
        push!(fluxes, target => FluxTerm(spec.rate, weight))
    end
    return Tuple(fluxes)
end

"""Compile realized process rates into one static equation per requested concrete tracer."""
function compile_model_tendencies(processes::AbstractVector; target_order::Tuple)
    return compile_tendencies(group_fluxes(model_fluxes(processes); target_order))
end
