"""Runtime parameterization and box-ODE utilities."""
module Runtime

using Oceananigans.Biogeochemistry:
    AbstractContinuousFormBiogeochemistry,
    required_biogeochemical_auxiliary_fields,
    required_biogeochemical_tracers

using ..Processes: parameter_domain_valid, validate_parameter_constraints

export parameterized
export ode_problem, apply_adjustment!
export active_parameters, realize_parameters, Shared

function realize_parameters end

"""
    apply_adjustment!(state, bgc, name::Symbol)

Apply the named [`StateAdjustment`](@ref Agate.Processes.StateAdjustment) once
to a one-based box state vector in tracer order. Return the signed change in
the stored concentration. Trailing diagnostic integrals are untouched.
Use a `parameterized` model to read active parameter values.

The caller controls ordering and timing. For a reaction with adjustments at
both boundaries, call this function before advancing the reaction and again
afterwards. Start retries from the original state. Neither `ode_problem`
nor Oceananigans schedules adjustments automatically.
"""
function apply_adjustment!(state::AbstractVector, bgc, name::Symbol)
    Base.require_one_based_indexing(state)
    length(state) >= length(required_biogeochemical_tracers(bgc)) ||
        throw(DimensionMismatch("State must include all model tracers."))
    metadata = bgc.metadata
    hasproperty(metadata, :state_adjustments) &&
    hasproperty(metadata.state_adjustments, name) ||
        throw(ArgumentError("Unknown state adjustment :$name."))
    return getproperty(metadata.state_adjustments, name)(state, bgc)
end

include("active_parameters.jl")
include("ode_problem.jl")

end # module
