"""Return the implicit material ratio operand for this plankton entity, if needed."""
function _material_ratio_operand(
    context::CompileContext, plankton::Symbol, element::Symbol, position
)
    ratios = getproperty(context.definition.composition_refs, plankton)
    hasproperty(ratios, element) || return ()
    ref = getproperty(ratios, element)
    return (parameter_operand(ref, context, (plankton=position,)),)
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
        target = _scalar_component_target(context.layout, getproperty(targets, element))
        operands = isnothing(fraction) ? suffix : (fraction, suffix...)
        push!(routes, target => Weight{1}(operands))
    end
    return Tuple(routes)
end
