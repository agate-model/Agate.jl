"""Return the implicit material ratio operand for this plankton entity, if needed."""
function _material_ratio_operand(
    context::CompileContext, plankton::Symbol, element::Symbol, position
)
    ratios = getproperty(context.definition.composition_refs, plankton)
    hasproperty(ratios, element) || return ()
    ref = getproperty(ratios, element)
    return (parameter_operand(ref, context, (plankton=position,)),)
end

# Accumulate routes before forming the static tuple for each rate. The operands
# keep their concrete types in Weight without specializing these setup loops on each index.
function _append_product_routes!(routes, target::Symbol, refs, context, operands)
    @nospecialize operands
    push!(routes, _scalar_component_target(context.layout, target) => Weight{1}(operands))
    return nothing
end

function _append_product_routes!(routes, target::CoupledProduct, refs, context, operands)
    @nospecialize operands
    pool(name) = _scalar_component_target(context.layout, name)
    if isnothing(target.fraction)
        push!(routes, pool(target.pool) => Weight{1}(operands))
    else
        fraction = parameter_operand(refs.fraction, context)
        remaining = ComplementOp((fraction,))
        push!(routes, pool(target.pool) => Weight{1}((operands..., remaining)))
        operands = (operands..., fraction)
        push!(routes, pool(target.divert_to) => Weight{1}(operands))
    end
    return _append_coupled_routes!(routes, target, refs, context, operands)
end

function _append_flux_coupling!(routes, named, context, source, operands=())
    @nospecialize operands
    coupling = get(named.process.couplings, source, nothing)
    isnothing(coupling) && return nothing
    refs = named.binding_refs.couplings[source]
    return _append_coupled_routes!(routes, coupling, refs, context, operands)
end

function _append_coupled_routes!(routes, target, refs, context, operands)
    @nospecialize operands
    for (sign, targets) in ((1, target.gains), (-1, target.losses)),
        (name, ratio) in pairs(targets)

        pool = _scalar_component_target(context.layout, name)
        ratios = map(_ratio_bindings(name, ratio)) do (key, _)
            return parameter_operand(refs[key], context)
        end
        push!(routes, pool => Weight{sign}((operands..., ratios...)))
    end
    return nothing
end

function _append_element_routes!(
    routes,
    named::CanonicalProcess,
    context::CompileContext,
    element::Symbol,
    suffix::Tuple,
    axis_positions::NamedTuple=NamedTuple(),
)
    @nospecialize suffix
    product_targets = named.semantic_facts.product_targets
    isnothing(product_targets) && return nothing
    fractions = map(named.binding_refs.products.fractions) do refs
        return parameter_operand(refs.fraction, context, axis_positions)
    end
    remainder = isempty(fractions) ? nothing : ComplementOp(values(fractions))
    for (product, targets) in pairs(product_targets)
        fraction = get(fractions, product, remainder)
        refs = named.binding_refs.products.couplings[product][element]
        operands = isnothing(fraction) ? suffix : (fraction, suffix...)
        _append_product_routes!(routes, targets[element], refs, context, operands)
    end
    return nothing
end
