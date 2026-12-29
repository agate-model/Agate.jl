using Adapt

using ..Runtime: ParameterizedBGC, evaluate_tendency
import ..Runtime: _runtime_bgc, prepare_ode_tracers
using ..Compilation: box_tracers
using OceanBioME: ContinuousBiogeochemistry
using Oceananigans.Biogeochemistry: AbstractContinuousFormBiogeochemistry
using Oceananigans.Fields: ZeroField

import Oceananigans.Biogeochemistry:
    biogeochemical_drift_velocity,
    biogeochemical_transition,
    required_biogeochemical_auxiliary_fields,
    required_biogeochemical_tracers

"""Concrete Oceananigans biogeochemistry built from static compiled equations."""
struct AgateBGC{Parameters,Equations,SinkingVelocities,Metadata,AuxiliaryFields} <:
       AbstractContinuousFormBiogeochemistry
    parameters::Parameters
    equations::Equations
    sinking_velocities::SinkingVelocities
    metadata::Metadata
end

function AgateBGC(
    parameters, equations::NamedTuple, auxiliary_fields::Tuple, sinking_velocities, metadata
)
    return AgateBGC{
        typeof(parameters),
        typeof(equations),
        typeof(sinking_velocities),
        typeof(metadata),
        auxiliary_fields,
    }(
        parameters, equations, sinking_velocities, metadata
    )
end

@inline function Adapt.adapt_structure(
    to, bgc::AgateBGC{Parameters,Equations,SinkingVelocities,Metadata,AuxiliaryFields}
) where {Parameters,Equations,SinkingVelocities,Metadata,AuxiliaryFields}
    # `metadata` is host-side introspection/setup state. Device kernel copies must not
    # carry Symbol-valued metadata because GPU kernel arguments must be bitstypes.
    adapted_metadata = to === identity ? bgc.metadata : nothing
    return AgateBGC(
        Adapt.adapt(to, bgc.parameters),
        Adapt.adapt(to, bgc.equations),
        AuxiliaryFields,
        Adapt.adapt(to, bgc.sinking_velocities),
        adapted_metadata,
    )
end

# Parameterized CPU models retain ordinary diagnostic metadata. The parameter
# input plan is needed only to prepare the map on the original BGC.
@inline function _runtime_bgc(bgc::AgateBGC)
    hasproperty(bgc.metadata, :parameter_inputs) || return bgc
    names = filter(!=(:parameter_inputs), keys(bgc.metadata))
    return AgateBGC(
        bgc.parameters,
        bgc.equations,
        required_biogeochemical_auxiliary_fields(bgc),
        bgc.sinking_velocities,
        NamedTuple{names}(bgc.metadata),
    )
end

function prepare_ode_tracers(bgc::AgateBGC, names)
    hasproperty(bgc.metadata, :rate_specs_by_process) || return map(Val, names)
    return box_tracers(bgc.metadata.rate_specs_by_process, bgc.equations)
end

prepare_ode_tracers(bgc::ParameterizedBGC, names) = prepare_ode_tracers(bgc.bgc, names)

@inline required_biogeochemical_tracers(bgc::AgateBGC) = keys(bgc.equations)

@inline required_biogeochemical_tracers(bgc::ParameterizedBGC) =
    required_biogeochemical_tracers(bgc.bgc)

@inline function required_biogeochemical_tracers(
    ::Type{<:AgateBGC{Parameters,Equations}}
) where {Parameters,Equations<:NamedTuple}
    return fieldnames(Equations)
end

@inline required_biogeochemical_auxiliary_fields(
    ::AgateBGC{Parameters,Equations,SinkingVelocities,Metadata,AuxiliaryFields}
) where {Parameters,Equations,SinkingVelocities,Metadata,AuxiliaryFields} = AuxiliaryFields

@inline required_biogeochemical_auxiliary_fields(bgc::ParameterizedBGC) =
    required_biogeochemical_auxiliary_fields(bgc.bgc)

@inline function required_biogeochemical_auxiliary_fields(
    ::Type{<:AgateBGC{Parameters,Equations,SinkingVelocities,Metadata,AuxiliaryFields}}
) where {Parameters,Equations,SinkingVelocities,Metadata,AuxiliaryFields}
    return AuxiliaryFields
end

@inline function (bgc::AgateBGC)(val_name::Val, args...)
    return evaluate_tendency(bgc, val_name, args...)
end

const AgateBiogeochemistry = Union{AgateBGC,ParameterizedBGC{<:AgateBGC}}

# Keep cell values together instead of expanding large tracer sets into positional calls.
@inline function biogeochemical_transition(
    i, j, k, grid, bgc::AgateBiogeochemistry, tracer::Val, clock, fields
)
    names = (
        required_biogeochemical_tracers(bgc)...,
        required_biogeochemical_auxiliary_fields(bgc)...,
    )
    # Put @inbounds inside the closure so unused tracers need no device-side checks.
    inputs = ntuple(n -> @inbounds(fields[names[n]][i, j, k]), Val(length(names)))
    return evaluate_tendency(bgc, tracer, clock.time, inputs)
end

@inline function biogeochemical_transition(
    i,
    j,
    k,
    grid,
    bgc::ContinuousBiogeochemistry{<:AgateBiogeochemistry},
    tracer::Val,
    clock,
    fields,
)
    return biogeochemical_transition(
        i, j, k, grid, bgc.underlying_biogeochemistry, tracer, clock, fields
    )
end

@inline function biogeochemical_drift_velocity(bgc::ParameterizedBGC, val_name::Val)
    return biogeochemical_drift_velocity(bgc.bgc, val_name)
end

@inline function biogeochemical_drift_velocity(bgc::AgateBGC, ::Val{Tracer}) where {Tracer}
    sv = bgc.sinking_velocities
    w = if sv !== nothing && hasproperty(sv, Tracer)
        getproperty(sv, Tracer)
    else
        ZeroField()
    end
    return (u=ZeroField(), v=ZeroField(), w)
end
