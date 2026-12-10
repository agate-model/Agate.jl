"""Composable process-based plankton biogeochemistry for Oceananigans."""
module Agate

include("ModelFamilies/ModelFamilies.jl")
include("Library/Library.jl")
include("Components/Components.jl")
include("Parameters/Parameters.jl")
include("Processes/Processes.jl")
include("Runtime/Runtime.jl")
include("Compilation/Compilation.jl")
include("Construction/Construction.jl")
include("Onyx/Onyx.jl")
include("Integrations/Integrations.jl")
include("Introspection.jl")
include("Diagnostics/Diagnostics.jl")

using .Processes: ModelDefinition

export Library
export ModelFamilies
export Parameters
export Components
export Processes
export Runtime
export Diagnostics
export Construction
export Integrations
export Introspection
export ModelDefinition

end # module
