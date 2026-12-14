function _factor_input_operand(
    input::FactorDriver, context::CompileContext, ::CanonicalProcess, ::NamedTuple
)
    return input_operand(context.layout, input.identity)
end

function _factor_input_operand(
    input::FactorComponent, context::CompileContext, ::CanonicalProcess, ::NamedTuple
)
    target = _scalar_component_target(context.layout, input.component)
    return input_operand(context.layout, target)
end

function _factor_input_operand(
    input::FactorPlanktonState,
    context::CompileContext,
    ::CanonicalProcess,
    axis_positions::NamedTuple,
)
    layout = context.layout
    hasproperty(axis_positions, :plankton) || throw(
        ArgumentError(
            "plankton-state factor input requires a realized :plankton axis position"
        ),
    )
    position = axis_positions.plankton
    position.component === input.reference.plankton || throw(
        ArgumentError(
            "plankton-state factor input :$(input.reference.plankton).$(input.reference.state) " *
            "must reference the current logical plankton :$(position.component)",
        ),
    )
    tracer = state_tracer(layout, input.reference, position.component_index)
    return input_operand(layout, tracer)
end

function _factor_input_operand(
    input::FactorProcessRequirement,
    context::CompileContext,
    named::CanonicalProcess,
    axis_positions::NamedTuple,
)
    ref = getproperty(named.binding_refs.process, input.requirement_name)
    return parameter_operand(ref, context, axis_positions)
end

_factor_inputs(factor::AbstractFactor, ::CanonicalProcess) = factor_inputs(factor)
function _factor_inputs(factor::QuotaResponse, named::CanonicalProcess)
    reference = only(named.semantic_facts.plankton_states)
    variable = PlanktonStateRef(reference.plankton, factor.variable_state)
    return (FactorPlanktonState(variable), FactorPlanktonState(reference))
end

function _factor_op(
    context::CompileContext,
    named::CanonicalProcess,
    factor::AbstractFactor,
    refs,
    axis_positions::NamedTuple,
)
    input_operands = Tuple(
        _factor_input_operand(input, context, named, axis_positions) for
        input in _factor_inputs(factor, named)
    )
    subfactors = factor_subfactors(factor)
    subfactor_operands = if isempty(subfactors)
        ()
    else
        subfactor_ops = Tuple(
            _factor_op(
                context,
                named,
                subfactor,
                getproperty(refs.subfactors, name),
                axis_positions,
            ) for (name, subfactor) in pairs(subfactors)
        )
        (TupleOp(subfactor_ops),)
    end
    parameter_operands = Tuple(
        parameter_operand(ref, context, axis_positions) for ref in values(refs.parameters)
    )
    return FactorOp(
        formulation(factor),
        (input_operands..., subfactor_operands..., parameter_operands...),
    )
end

# Compiled subfactors occupy the sole TupleOp, after any direct factor inputs.
function compiled_subfactors(op::FactorOp, ::AbstractFactor)
    return only(operand.operands for operand in op.operands if operand isa TupleOp)
end

function _factor_ops(
    context::CompileContext, named::CanonicalProcess, axis_positions::NamedTuple
)
    return Tuple(
        _factor_op(
            context,
            named,
            factor,
            getproperty(named.binding_refs.factors, name),
            axis_positions,
        ) for (name, factor) in pairs(factors(named))
    )
end
