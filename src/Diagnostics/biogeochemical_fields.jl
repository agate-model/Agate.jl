using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.Fields: Field, ConstantField
using Oceananigans.Grids: Center
using OceanBioME.Models.NutrientsPlanktonDetritusModels: NutrientsPlanktonDetritus
using ..Construction: AgateBGC
using ..Runtime: ParameterizedBGC
using ..Integrations: NPDPlankton, _exchange_tracers, _dependencies

# Resolve the same runtime inputs as the prognostic coupling, on the host.
_diagnostic_binding(bgc::Union{AgateBGC,ParameterizedBGC}) = (bgc, (), ())
_diagnostic_binding(bgc::NutrientsPlanktonDetritus) = _diagnostic_binding(bgc.plankton)
_diagnostic_binding(p::NPDPlankton) = (p.runtime, _exchange_tracers(p), _dependencies(p))
function _diagnostic_binding(bgc)
    hasproperty(bgc, :underlying_biogeochemistry) &&
        return _diagnostic_binding(bgc.underlying_biogeochemistry)
    throw(ArgumentError("Live diagnostic fields require an Agate biogeochemical runtime."))
end

function _live_field(fields, name)
    hasproperty(fields, name) || throw(ArgumentError("Missing live diagnostic input :$name."))
    return getproperty(fields, name)
end

function _live_inputs(model, bgc, exchanges, dependencies)
    tracers = map(required_biogeochemical_tracers(bgc)) do name
        # NPD exchange pools are virtual inputs, as in _runtime_tracer_value.
        name in exchanges && return ConstantField(zero(eltype(model.grid)))
        return _live_field(model.tracers, name)
    end
    auxiliaries = map(required_biogeochemical_auxiliary_fields(bgc)) do name
        fields = name in dependencies ? model.tracers : model.auxiliary_fields
        return _live_field(fields, name)
    end
    return (tracers..., auxiliaries...)
end

@inline function _diagnostic_cell(i, j, k, grid, terms, parameters, fields...)
    args = map(f -> @inbounds(f[i, j, k]), fields)
    return _sum_fluxes(terms, (; parameters), args)
end

_field_label(label::Symbol) = label
_field_label(label::NamedTuple) = join((label.process, label.tracer, label.factor...), "_")
_selector_name(selector::Symbol) = selector
_selector_name(selector::Type) = selector === Grazing ? :Grazing : nameof(selector)

"""
    biogeochemical_fields(model, selector; tracer=nothing, specific=false, normalize_by=nothing)

Return a named tuple of cell-centred Oceananigans computed fields for an Agate-backed
spatial model. Select one quantity or a tuple of quantities, using the same tracer
and normalization options as [`biogeochemical_diagnostics`](@ref). Field names combine
the selector and diagnostic key, with a normalization suffix where applicable.
Compute the fields on demand or pass them to an Oceananigans output writer.
For NPD coupling the fields describe the Agate component's rates.
"""
function biogeochemical_fields(model, selector; tracer=nothing, specific::Bool=false,
                               normalize_by::Union{Nothing,Symbol}=nothing)
    bgc, exchanges, dependencies = _diagnostic_binding(model.biogeochemistry)
    inputs = _live_inputs(model, bgc, exchanges, dependencies)
    selectors = selector isa Tuple ? selector : (selector,)
    suffix = isnothing(normalize_by) ? (specific ? "_specific" : "") : "_per_$normalize_by"
    outputs = Pair{Symbol,Any}[]
    for quantity in selectors
        d = _select_diagnostics(bgc, quantity, tracer, specific, normalize_by)
        for (label, terms) in zip(d.labels, d.terms)
            name = Symbol(_selector_name(quantity), "_", _field_label(label), suffix)
            op = KernelFunctionOperation{Center,Center,Center}(
                _diagnostic_cell, model.grid, terms, bgc.parameters, inputs...
            )
            push!(outputs, name => Field(op))
        end
    end
    names = Tuple(first.(outputs))
    length(unique(names)) == length(names) || throw(ArgumentError("Duplicate diagnostic field names."))
    return NamedTuple{names}(Tuple(last.(outputs)))
end
