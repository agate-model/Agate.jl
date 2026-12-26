function process_rate_specs(
    named::CanonicalProcess{Process}, context::CompileContext
) where {Process<:Loss}
    pools = map(participants(named)) do names
        return only(_realize_participants(names, context.layout))
    end
    positions = map(pool -> pool.position, pools)
    tracers = map(pool -> pool.tracer, values(pools))
    rate = _qualified_rate(named, context, positions, named.binding_refs.process, tracers)
    source = pools.source.tracer
    return (RateSpec(rate, (; source), (source => Weight{-1}(),)),)
end
