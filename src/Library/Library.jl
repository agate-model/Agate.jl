"""Reusable scientific kernels and allometric utilities."""
module Library

include("Allometry/Allometry.jl")
include("chemistry.jl")
include("light.jl")
include("mortality.jl")
include("nutrients.jl")
include("predation.jl")
include("remineralization.jl")
include("temperature.jl")

using .Allometry
using .Chemistry
using .Light
using .Mortality
using .Nutrients
using .Predation
using .Remineralization
using .Temperature

end # module
