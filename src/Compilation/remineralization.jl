function process_rate_specs(
    named::CanonicalProcess{Process}, context::CompileContext
) where {Process<:Remineralization}
    process = named.process
    layout = context.layout
    destination = only(_realize_participants((_product_pool(process.destination),), layout))
    rates = RateSpec[]

    for source in _realize_participants(process.sources, layout)
        binding_refs = getproperty(named.binding_refs.process, source.component)
        positions = (source=source.position, destination=destination.position)
        rate = _qualified_rate(named, context, positions, binding_refs, (source.tracer,))
        routes = Pair[source.tracer => Weight{-1}()]
        _append_product_routes!(
            routes,
            process.destination,
            named.binding_refs.products,
            named,
            context,
            positions,
            (),
        )
        push!(rates, RateSpec(rate, (source=source.tracer,), Tuple(routes)))
    end
    return Tuple(rates)
end
