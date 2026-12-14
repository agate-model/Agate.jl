function process_rate_specs(
    named::CanonicalProcess{Process}, context::CompileContext
) where {Process<:Remineralization}
    process = named.process
    layout = context.layout
    destination = _scalar_component_target(layout, process.destination)
    rates = RateSpec[]

    for source_component in process.sources
        binding_refs = getproperty(named.binding_refs.process, source_component)
        source = _scalar_component_target(layout, source_component)
        rate_ref = binding_refs.rate
        rate = RateOp(
            process.formulation,
            (input_operand(layout, source), parameter_operand(rate_ref, context)),
        )
        routes = (source => Weight{-1}(), destination => Weight{1}())
        push!(rates, RateSpec(rate, (; source), routes))
    end
    return Tuple(rates)
end
