"""Introspection helpers for constructed Agate biogeochemistry instances.

These functions are meant for interactive use (REPL / notebooks): they let you
inspect what a constructed model exposes without digging into generated types.
"""
module Introspection

export tracer_names
export tracer_indices
export auxiliary_field_names
export runtime_parameter_names
export parameter_domains
export model_settings
export pfts
export plankton_tracers
export plankton_diameters
export nonplankton_tracers
export tracer_groups
export interaction_matrix
export realized_rate_records
export model_summary
export describe

import Oceananigans.Biogeochemistry:
    required_biogeochemical_auxiliary_fields, required_biogeochemical_tracers

import ..Components: component_entities
using ..Construction: AgateBGC
using ..Runtime: ParameterizedBGC
using ..Integrations: NPDPlankton
using ..Compilation: FluxTerm, Weight

@inline _introspection_target(x) = x
@inline _introspection_target(x::NPDPlankton) = x.runtime

@inline function preview_list(xs; n::Int=12)
    m = length(xs)
    if m <= n
        return join(string.(xs), ", ")
    end
    head = join(string.(xs[1:n]), ", ")
    return head * ", ... (" * string(m) * ")"
end

"""    tracer_names(bgc) -> Vector{Symbol}

Return the ordered tracer symbols required by `bgc`.

This helper is intended for interactive inspection, so it materializes the
underlying tracer-name tuple as a `Vector{Symbol}`.

The ordering matches Oceananigans / OceanBioME state-vector conventions.
"""
@inline tracer_names(bgc)::Vector{Symbol} =
    collect(required_biogeochemical_tracers(_introspection_target(bgc)))

"""    tracer_indices(bgc) -> NamedTuple

Return a mapping from each tracer name to its one-based position in the ODE state vector.
For example, `tracer_indices(bgc).P_1` selects phytoplankton tracer `P_1`.
"""
function tracer_indices(bgc)
    names = Tuple(required_biogeochemical_tracers(_introspection_target(bgc)))
    return NamedTuple{names}(ntuple(identity, length(names)))
end

"""    auxiliary_field_names(bgc) -> Vector{Symbol}

Return the ordered auxiliary field symbols required by `bgc`.

Auxiliary fields are non-tracer state fields (for example, light or temperature)
that appear in tracer tendencies.
"""
@inline auxiliary_field_names(bgc)::Vector{Symbol} =
    collect(required_biogeochemical_auxiliary_fields(_introspection_target(bgc)))

"""
    runtime_parameter_names(bgc) -> Vector{Symbol}

Return the parameter keys available on `bgc.parameters`.

This list describes the resolved parameter fields available on the constructed
biogeochemistry instance.
"""
function runtime_parameter_names(bgc)::Vector{Symbol}
    params = getproperty(_introspection_target(bgc), :parameters)
    return collect(propertynames(params))
end

function _model_metadata(bgc)
    target = _introspection_target(bgc)
    hasproperty(target, :metadata) || return nothing
    return getproperty(target, :metadata)
end

_route_sign(::Weight{Sign}) where {Sign} = Sign

_process_matches(entry, ::Nothing) = true
_process_matches(entry, name::Symbol) = entry.name === name
_process_matches(entry, kind::Type) = entry.process_type <: kind

function _rate_specs_by_process(bgc)
    metadata = _model_metadata(bgc)
    hasproperty(metadata, :rate_specs_by_process) ||
        throw(ArgumentError("Model has no realized-rate metadata."))
    return metadata.rate_specs_by_process
end

"""
    realized_rate_records(bgc, process=nothing)

Return realized rate records, optionally selected by process name or type. Each
record has `process`, `process_type`, `participants`, `rate`, `routes` and
`factor_definitions`. Participant values and route targets name realized tracers.

`rate` is the gross numerical rate. Each route has `target`, declared `sign` (±1),
and an opaque signed callable `term`. The declared sign distinguishes withdrawal
from gain even when both target the same tracer; `term` already includes this sign.
Reuse opaque callables in diagnostic term tuples, or call `rate(bgc, inputs)` and
`term(bgc, inputs)` with ordered tracer values followed by auxiliary values.
They read current parameters and retain the compiled model's input and parameter
layout; prepare them again after structural changes. For an `NPDPlankton` adapter,
direct evaluation uses its underlying runtime.
Distinct inventory records, duplicate events and repeated routes are preserved.
An unmatched process returns an empty collection. Selection and metadata inspection
take place on the host; select inventories explicitly in multi-state interactions.
"""
function realized_rate_records(bgc, process=nothing)
    return NamedTuple[
        (;
            process=entry.name,
            entry.process_type,
            spec.participants,
            spec.rate,
            routes=map(spec.routes) do (target, weight)
                return (;
                    target, sign=_route_sign(weight), term=FluxTerm(spec.rate, weight)
                )
            end,
            entry.factor_definitions,
        ) for entry in _rate_specs_by_process(bgc) if _process_matches(entry, process) for
        spec in entry.rate_specs
    ]
end

"""    model_settings(bgc) -> NamedTuple

Return resolved model-level settings. For an `NPDPlankton` adapter, return the
settings used by the adapter, including explicitly supplied standalone-runtime ratios.
"""
function model_settings(bgc)
    metadata = _model_metadata(bgc)
    (metadata === nothing || !hasproperty(metadata, :model_settings)) && return NamedTuple()
    return metadata.model_settings
end

@inline model_settings(plankton::NPDPlankton) = plankton.settings

"""    pfts(bgc) -> NamedTuple

Return a `NamedTuple` mapping plankton PFT symbols to realized SizeClass symbols.
Every realized PFT has one or more populations named `<pft>_<index>`.
Each population appears once independent of prognostic-state multiplicity.
PFT order follows the realized model layout.
"""
function pfts(bgc)
    metadata = _model_metadata(bgc)
    metadata === nothing && return NamedTuple()
    names = keys(metadata.pft_entities)
    return NamedTuple{names}(
        Tuple(collect(entities) for entities in values(metadata.pft_entities))
    )
end

"""    component_entities(bgc, component::Symbol) -> Tuple

Return the logical entities of one component across all its PFTs. For example,
`Shared(component_entities(bgc, :P)...)` selects each population of `:P` once,
even when a population has multiple state tracers.
"""
function component_entities(
    bgc::Union{AgateBGC,ParameterizedBGC,NPDPlankton}, component::Symbol
)
    metadata = _model_metadata(bgc)
    hasproperty(metadata, :component_entities) ||
        throw(ArgumentError("Model has no component metadata."))
    entities = metadata.component_entities
    hasproperty(entities, component) ||
        throw(ArgumentError("unknown component :$component"))
    return getproperty(entities, component)
end

"""    plankton_tracers(bgc) -> Vector{Symbol}

Return all plankton tracer symbols as a flat vector in runtime PFT/SizeClass order.
"""
function plankton_tracers(bgc)
    metadata = _model_metadata(bgc)
    metadata === nothing && return Symbol[]
    return collect(metadata.plankton_tracers)
end

"""    plankton_diameters(bgc) -> Vector

Return diameters in the order of the flattened values of `pfts(bgc)`, with one entry per
population even when it carries multiple prognostic state tracers. Each entry is a positive,
finite diameter or `nothing` for a population without a prescribed diameter.
Models without plankton return an empty vector.
"""
function plankton_diameters(bgc)
    metadata = _model_metadata(bgc)
    metadata === nothing && return []
    return collect(metadata.plankton_diameters)
end

"""    nonplankton_tracers(bgc) -> Vector{Symbol}

Return the tracer symbols that are not part of a plankton PFT.
"""
function nonplankton_tracers(bgc)
    plankton = Set(plankton_tracers(bgc))
    return [tracer for tracer in tracer_names(bgc) if tracer ∉ plankton]
end

"""    tracer_groups(bgc) -> NamedTuple

Return a structural grouping summary of the constructed tracer layout. `entities_by_pft`
contains realized SizeClass identities; `plankton` contains physical plankton tracers.
"""
function tracer_groups(bgc)
    return (
        all=tracer_names(bgc),
        plankton=plankton_tracers(bgc),
        nonplankton=nonplankton_tracers(bgc),
        entities_by_pft=pfts(bgc),
    )
end

"""Return the scientific domain constraints declared for one realized parameter."""
function parameter_domains(bgc, name::Symbol)
    metadata = _model_metadata(bgc)
    metadata === nothing && throw(ArgumentError("Model has no parameter metadata."))
    hasproperty(metadata.parameter_axes, name) ||
        throw(ArgumentError("Unknown parameter :$name."))
    return getproperty(metadata.parameter_axes, name).domains
end

function _interaction_parameter_names(bgc)
    metadata = _model_metadata(bgc)
    metadata === nothing && return ()
    return Tuple(
        name for (name, parameter) in pairs(metadata.parameter_axes) if
        parameter.runtime_bound && parameter.axes == (:consumer, :resource)
    )
end

function _interaction_parameter_metadata(bgc, kind::Symbol)
    target = _introspection_target(bgc)
    available = _interaction_parameter_names(target)
    kind in available || begin
        available_text = isempty(available) ? "none" : join(string.(available), ", ")
        throw(
            ArgumentError(
                "Unknown interaction matrix parameter: $kind. Available parameters are: $available_text.",
            ),
        )
    end
    metadata = getproperty(_model_metadata(target).parameter_axes, kind)
    hasproperty(target.parameters, kind) || throw(
        ArgumentError("Interaction parameter :$kind is missing from runtime parameters."),
    )
    matrix = getproperty(target.parameters, kind)
    applicable(size, matrix) && length(size(matrix)) == 2 ||
        throw(ArgumentError("Interaction parameter :$kind is not stored as a matrix."))
    return matrix, metadata
end

function _require_interaction_shape(matrix, rows, columns, kind::Symbol)
    expected = (length(rows), length(columns))
    size(matrix) == expected && return nothing

    return throw(
        ArgumentError(
            "Interaction matrix $kind has size $(size(matrix)); expected $expected from labelled interaction axes.",
        ),
    )
end

"""    interaction_matrix(bgc, parameter::Symbol) -> NamedTuple

Return a consumer-by-resource parameter matrix with realized entity labels.

`parameter` is the canonical model parameter identity, for example
`:palatability_matrix` or `:assimilation_matrix`. Each matrix uses the axes and labels of that
parameter rather than one model-global interaction topology. The returned `NamedTuple` contains
`parameter`, `matrix`, `rows`, `columns`, `edges`, `row_axis`, and `column_axis`. `edges`
contains only modeled interactions; the dense matrix may include additional storage cells.
"""
function interaction_matrix(bgc, parameter::Symbol)
    matrix, metadata = _interaction_parameter_metadata(bgc, parameter)
    rows, columns = map(collect, metadata.labels)
    _require_interaction_shape(matrix, rows, columns, parameter)

    return (
        parameter=parameter,
        matrix=matrix,
        rows=rows,
        columns=columns,
        edges=collect(metadata.applicability),
        row_axis=metadata.axes[1],
        column_axis=metadata.axes[2],
    )
end

"""    model_summary(bgc) -> NamedTuple

Return a compact summary of a constructed biogeochemistry instance.

The returned `NamedTuple` contains:

- `tracers::Vector{Symbol}`
- `auxiliary_fields::Vector{Symbol}`
- `runtime_parameter_names::Vector{Symbol}`
- `has_sinking_velocities::Bool`
"""
function model_summary(bgc)
    target = _introspection_target(bgc)
    return (
        tracers=tracer_names(target),
        auxiliary_fields=auxiliary_field_names(target),
        runtime_parameter_names=runtime_parameter_names(target),
        has_sinking_velocities=Base.hasproperty(target, :sinking_velocities) &&
                               getproperty(target, :sinking_velocities) !== nothing,
    )
end

"""
    describe([io], bgc; verbose=false)

Print a human-readable summary of `bgc`.

Set `verbose=true` to print full tracer / parameter lists.
"""
function describe(io::IO, bgc; verbose::Bool=false)
    s = model_summary(bgc)

    println(io, "Agate biogeochemistry instance")
    println(
        io,
        "  tracers (",
        length(s.tracers),
        "): ",
        verbose ? join(string.(s.tracers), ", ") : preview_list(s.tracers),
    )

    if isempty(s.auxiliary_fields)
        println(io, "  auxiliary fields: (none)")
    else
        println(
            io,
            "  auxiliary fields (",
            length(s.auxiliary_fields),
            "): ",
            if verbose
                join(string.(s.auxiliary_fields), ", ")
            else
                preview_list(s.auxiliary_fields)
            end,
        )
    end

    println(
        io,
        "  parameters (",
        length(s.runtime_parameter_names),
        "): ",
        if verbose
            join(string.(s.runtime_parameter_names), ", ")
        else
            preview_list(s.runtime_parameter_names)
        end,
    )
    println(io, "  sinking velocities: ", s.has_sinking_velocities ? "yes" : "no")

    return nothing
end

describe(bgc; kwargs...) = describe(stdout, bgc; kwargs...)

end # module
