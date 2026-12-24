"""Runtime parameterization and box-ODE utilities."""
module Runtime

using Oceananigans.Biogeochemistry:
    AbstractContinuousFormBiogeochemistry,
    required_biogeochemical_auxiliary_fields,
    required_biogeochemical_tracers

using ..Processes: parameter_domain_valid, validate_parameter_constraints

export parameterized
export ode_problem
export active_parameters, realize_parameters, Shared

function realize_parameters end

include("active_parameters.jl")
include("ode_problem.jl")

end # module
