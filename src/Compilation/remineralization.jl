function process_fluxes(
    named::CanonicalProcess{Process}, context::CompileContext
) where {Process<:Remineralization}
    process = named.process
    layout = context.layout
    destination = _scalar_component_target(layout, process.destination)
    fluxes = Any[]

    for source_component in process.sources
        start = length(fluxes) + 1
        slots = getproperty(named.binding_refs.process, source_component)
        source = _scalar_component_target(layout, source_component)
        rate_ref = slots.rate
        rate = RateOp(
            process.formulation,
            (input_operand(layout, source), parameter_operand(rate_ref, context)),
        )
        push!(
            fluxes,
            FluxSpec(source, rate, Weight{-1}()),
            FluxSpec(destination, rate, Weight{1}()),
        )
        identify_fluxes!(fluxes, start, (; source))
    end
    return Tuple(fluxes)
end
