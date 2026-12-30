using Adapt: @adapt_structure
using Oceananigans.AbstractOperations: KernelFunctionOperation, intersect_indices
import Oceananigans.Architectures: on_architecture
import Oceananigans.Fields: compute_at!
using Oceananigans.Fields: Field, ConstantField
using Oceananigans.Grids: Center
using OceanBioME: BoxModel
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields
using OceanBioME.Models.NutrientsPlanktonDetritusModels: NutrientsPlanktonDetritus
using ..Integrations: _exchange_tracers, _dependencies

# Resolve the same runtime inputs as the prognostic coupling, on the host.
_diagnostic_binding(bgc::Union{AgateBGC,ParameterizedBGC}) = (bgc, (), ())
_diagnostic_binding(bgc::NutrientsPlanktonDetritus) = _diagnostic_binding(bgc.plankton)
_diagnostic_binding(p::NPDPlankton) = (p.runtime, _exchange_tracers(p), _dependencies(p))
function _diagnostic_binding(bgc)
    hasproperty(bgc, :underlying_biogeochemistry) &&
        return _diagnostic_binding(bgc.underlying_biogeochemistry)
    return throw(
        ArgumentError("Live diagnostic fields require an Agate biogeochemical runtime.")
    )
end

function _live_field(fields, name)
    hasproperty(fields, name) ||
        throw(ArgumentError("Missing live diagnostic input :$name."))
    return getproperty(fields, name)
end

_live_tracer_fields(model) = model.tracers
_live_tracer_fields(model::BoxModel) = model.fields
function _live_auxiliary_fields(model)
    return merge(
        model.auxiliary_fields, biogeochemical_auxiliary_fields(model.biogeochemistry)
    )
end
function _live_auxiliary_fields(model::BoxModel)
    return merge(model.fields, biogeochemical_auxiliary_fields(model.biogeochemistry))
end

function _live_inputs(model, bgc, exchanges, dependencies)
    tracer_fields = _live_tracer_fields(model)
    auxiliary_fields = _live_auxiliary_fields(model)
    tracers = map(required_biogeochemical_tracers(bgc)) do name
        # NPD exchange pools are virtual inputs, as in _runtime_tracer_value.
        name in exchanges && return ConstantField(zero(eltype(model.grid)))
        return _live_field(tracer_fields, name)
    end
    auxiliaries = map(required_biogeochemical_auxiliary_fields(bgc)) do name
        fields = name in dependencies ? tracer_fields : auxiliary_fields
        return _live_field(fields, name)
    end
    return (tracers..., auxiliaries...)
end

# Keep one kernel argument even for large models, while refreshing each dependency
# at the time requested by Oceananigans.
struct DiagnosticInputs{Fields}
    fields::Fields
end

@adapt_structure DiagnosticInputs

function on_architecture(arch, inputs::DiagnosticInputs)
    return DiagnosticInputs(Tuple(on_architecture(arch, field) for field in inputs.fields))
end

function compute_at!(inputs::DiagnosticInputs, time)
    fields = inputs.fields
    # Static indices avoid boxing large tuples of different field types.
    ntuple(Val(length(fields))) do i
        compute_at!(fields[i], time)
        return nothing
    end
    return inputs
end

@inline function _diagnostic_cell(i, j, k, grid, terms, parameters, inputs)
    fields = inputs.fields
    args = ntuple(n -> @inbounds(fields[n][i, j, k]), Val(length(fields)))
    return _sum_fluxes(terms, (; parameters), args)
end

"""
    biogeochemical_fields(model, selector; tracer=nothing, specific=false, normalize_by=nothing)

Return a named tuple of cell-centred Oceananigans computed fields for an Agate-backed
BoxModel or spatial model. Select one quantity or a tuple of quantities, using the same tracer
and normalization options as [`biogeochemical_diagnostics`](@ref). Field names combine
the selector and diagnostic key, with a normalization suffix where applicable.
Compute the fields on demand or pass them to an Oceananigans output writer.
For NPD coupling the fields describe the Agate component's rates.
"""
function biogeochemical_fields(model, selector; kwargs...)
    bgc, exchanges, dependencies = _diagnostic_binding(model.biogeochemistry)
    inputs = DiagnosticInputs(_live_inputs(model, bgc, exchanges, dependencies))
    indices = intersect_indices((Center, Center, Center), inputs.fields...)
    rates = biogeochemical_diagnostics(bgc, selector; kwargs...)
    fields = map(rates.selection.terms) do terms
        op = KernelFunctionOperation{Center,Center,Center}(
            _diagnostic_cell, model.grid, terms, bgc.parameters, inputs
        )
        return Field(op; indices)
    end
    return NamedTuple{keys(rates)}(fields)
end
