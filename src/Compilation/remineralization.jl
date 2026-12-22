function process_rate_specs(
    named::CanonicalProcess{Process}, context::CompileContext
) where {Process<:Remineralization}
    process = named.process
    layout = context.layout
    destination = only(_realize_participants((process.destination,), layout))
    rates = RateSpec[]

    for source in _realize_participants(process.sources, layout)
        binding_refs = getproperty(named.binding_refs.process, source.component)
        positions = (source=source.position, destination=destination.position)
        rate = RateOp(
            process.formulation,
            (
                input_operand(layout, source.tracer),
                parameter_operand(binding_refs.rate, context),
            );
            factors=_factor_ops(context, named, positions),
        )
        routes = (source.tracer => Weight{-1}(), destination.tracer => Weight{1}())
        push!(rates, RateSpec(rate, (source=source.tracer,), routes))
    end
    return Tuple(rates)
end
