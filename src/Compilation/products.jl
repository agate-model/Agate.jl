"""Return the implicit material ratio operand for this plankton entity, if needed."""
function _material_ratio_operand(
    context::CompileContext, plankton::Symbol, element::Symbol, position
)
    ratios = getproperty(context.definition.composition_refs, plankton)
    hasproperty(ratios, element) || return ()
    ref = getproperty(ratios, element)
    return (parameter_operand(ref, context, (plankton=position,)),)
end

function _product_routes(target::Symbol, refs, context, operands)
    return (_scalar_component_target(context.layout, target) => Weight{1}(operands),)
end

function _product_routes(target::CoupledProduct, refs, context, operands)
    pool(name) = _scalar_component_target(context.layout, name)
    routes = Pair[]
    if isnothing(target.fraction)
        push!(routes, pool(target.pool) => Weight{1}(operands))
    else
        fraction = parameter_operand(refs.fraction, context)
        remaining = ComplementOp((fraction,))
        push!(routes, pool(target.pool) => Weight{1}((operands..., remaining)))
        operands = (operands..., fraction)
        push!(routes, pool(target.divert_to) => Weight{1}(operands))
    end
    for (sign, targets) in ((1, target.gains), (-1, target.losses)), name in keys(targets)
        ratio = parameter_operand(refs[Symbol(:ratio_, name)], context)
        push!(routes, pool(name) => Weight{sign}((operands..., ratio)))
    end
    return Tuple(routes)
end

function _product_routes_for_element(
    named::CanonicalProcess,
    product_targets::NamedTuple,
    context::CompileContext,
    element::Symbol;
    axis_positions::NamedTuple=NamedTuple(),
    suffix::Tuple=(),
)
    fractions = map(named.binding_refs.products.fractions) do refs
        return parameter_operand(refs.fraction, context, axis_positions)
    end
    remainder = isempty(fractions) ? nothing : ComplementOp(values(fractions))
    routes = Pair[]
    for (product, targets) in pairs(product_targets)
        fraction = get(fractions, product, remainder)
        refs = named.binding_refs.products.couplings[product][element]
        operands = isnothing(fraction) ? suffix : (fraction, suffix...)
        append!(routes, _product_routes(targets[element], refs, context, operands))
    end
    return Tuple(routes)
end
