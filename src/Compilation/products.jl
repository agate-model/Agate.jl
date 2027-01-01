"""Return the implicit material ratio operand for this plankton entity, if needed."""
function _material_ratio_operand(
    context::CompileContext, plankton::Symbol, element::Symbol, position
)
    ratios = getproperty(context.definition.composition_refs, plankton)
    hasproperty(ratios, element) || return ()
    ref = getproperty(ratios, element)
    return (parameter_operand(ref, context, (plankton=position,)),)
end

# Avoid compiling the generic Pair constructor for every combination of operand indices.
function _append_route!(routes, target::Symbol, weight::Weight)
    @nospecialize weight
    push!(routes, Pair{Symbol,typeof(weight)}(target, weight))
    return nothing
end

# Accumulate routes before forming the static tuple for each rate. The operands
# keep their concrete types in Weight without specializing these setup loops on each index.
function _append_product_routes!(
    routes, target::Symbol, refs, named, context, positions, operands
)
    @nospecialize operands
    pool = _scalar_component_target(context.layout, target)
    return _append_route!(routes, pool, Weight{1}(operands))
end

function _route_operands(named, context, positions, refs, operands)
    @nospecialize operands
    isempty(refs.factor_indices) && return operands
    weights = map(refs.factor_indices) do i
        entry = named.binding_refs.route_factors[i]
        return _factor_op(context, named, entry.factor, entry.bindings, positions)
    end
    return (operands..., weights...)
end

function _append_product_routes!(
    routes, target::CoupledProduct, refs, named, context, positions, operands
)
    @nospecialize operands
    operands = _route_operands(named, context, positions, refs, operands)
    pool(name) = _scalar_component_target(context.layout, name)
    if isnothing(refs.fraction)
        _append_route!(routes, pool(target.pool), Weight{1}(operands))
    else
        fraction = parameter_operand(refs.fraction, context)
        remaining = ComplementOp((fraction,))
        _append_route!(routes, pool(target.pool), Weight{1}((operands..., remaining)))
        operands = (operands..., fraction)
        _append_route!(routes, pool(target.divert_to), Weight{1}(operands))
    end
    _append_coupled_routes!(routes, refs, context, operands)
    for group in refs.groups
        weighted = _route_operands(named, context, positions, group, operands)
        _append_coupled_routes!(routes, group, context, weighted)
    end
    return nothing
end

function _append_flux_coupling!(routes, named, context, source, positions, operands=())
    @nospecialize operands
    hasproperty(named.binding_refs, :couplings) || return nothing
    refs = get(named.binding_refs.couplings, source, nothing)
    isnothing(refs) && return nothing
    weighted = _route_operands(named, context, positions, refs, operands)
    return _append_coupled_routes!(routes, refs, context, weighted)
end

function _append_coupled_routes!(routes, refs, context, operands)
    @nospecialize operands
    for route in refs.routes
        pool = _scalar_component_target(context.layout, route.pool)
        ratios = map(ref -> parameter_operand(ref, context), route.ratios)
        _append_route!(routes, pool, Weight{route.sign}((operands..., ratios...)))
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
        _append_product_routes!(
            routes, targets[element], refs, named, context, axis_positions, operands
        )
    end
    return nothing
end
