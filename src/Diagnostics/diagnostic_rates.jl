import ..Runtime: prepare_ode_diagnostics

_field_label(label::Symbol) = label
_field_label(label::NamedTuple) = join((label.process, label.tracer, label.factor...), "_")
_selector_name(selector::Symbol) = selector
_selector_name(selector::Type) = selector === Grazing ? :Grazing : nameof(selector)

# Keep selection and symbolic names on the host. Only the numerical terms are
# passed to spatial kernels. The evaluator reads the current model parameters.
struct DiagnosticRates{Names,Selection}
    selection::Selection
end
Base.keys(::DiagnosticRates{Names}) where {Names} = Names
Base.length(rates::DiagnosticRates) = length(keys(rates))

@inline function (rates::DiagnosticRates{Names})(bgc, state, aux::Tuple) where {Names}
    return NamedTuple{Names}(_evaluate_diagnostics(rates.selection, bgc, state, aux))
end

function (rates::DiagnosticRates)(bgc, state; auxiliary=(;), t=0)
    source = ode_auxiliary_source(rates.selection.auxiliaries, auxiliary)
    return rates(bgc, state, ode_auxiliary_values(source, t))
end

"""
    biogeochemical_diagnostics(bgc, selector; tracer=nothing, specific=false, normalize_by=nothing)

Prepare a reusable diagnostic evaluator for online sampling or integration. A tuple
of selectors requests separate named quantities, with the same names as
[`biogeochemical_fields`](@ref). `keys(rates)` gives the output order.

Call `rates(bgc, state; auxiliary, t)` with the original model (or its current
parameterization), complete tracer state and forcing. Use `diagnostics=rates` in
`ode_problem` to integrate these rates as cumulative diagnostic variables.

`tracer` selects realized tracers or groups. Raw processes and `Tendency` return
signed tracer contributions; standard rates are grouped by reference biomass.
`specific=true` selects analytical rates per unit of the output tracer;
`normalize_by` instead specifies a realized denominator tracer. Unsupported or
ambiguous normalizations raise an error. Limitation factors are dimensionless.
See the biogeochemical diagnostics guide for scientific definitions and units.
"""
function biogeochemical_diagnostics(
    bgc,
    selector;
    tracer=nothing,
    specific::Bool=false,
    normalize_by::Union{Nothing,Symbol}=nothing,
)
    selectors = selector isa Tuple ? selector : (selector,)
    isempty(selectors) && throw(ArgumentError("Select at least one diagnostic."))
    suffix = isnothing(normalize_by) ? (specific ? "_specific" : "") : "_per_$normalize_by"
    names, terms = Symbol[], Any[]
    for quantity in selectors
        d = _select_diagnostics(bgc, quantity, tracer, specific, normalize_by)
        for (label, rate_terms) in zip(d.labels, d.terms)
            push!(names, Symbol(_selector_name(quantity), "_", _field_label(label), suffix))
            push!(terms, rate_terms)
        end
    end
    length(unique(names)) == length(names) ||
        throw(ArgumentError("Duplicate diagnostic names."))
    selection = _diagnostic_evaluator(bgc, Tuple(names), Tuple(terms))
    return DiagnosticRates{Tuple(names),typeof(selection)}(selection)
end

function prepare_ode_diagnostics(bgc, selectors::Union{Type,Symbol,Tuple})
    return biogeochemical_diagnostics(bgc, selectors)
end
function prepare_ode_diagnostics(bgc, rates::DiagnosticRates)
    rates.selection.tracers == Val(required_biogeochemical_tracers(bgc)) &&
    rates.selection.auxiliaries == required_biogeochemical_auxiliary_fields(bgc) ||
        throw(ArgumentError("Diagnostic inputs do not match the ODE model."))
    return rates
end
