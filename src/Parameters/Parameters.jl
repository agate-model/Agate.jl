"""Runtime parameters, construction-only parameters, and setup-time defaults."""
module Parameters

export AllometricPalatability, BroadcastConsumerAcrossResources, InteractionMatrix

include("parameter_types.jl")
include("interaction_derivations.jl")

end
