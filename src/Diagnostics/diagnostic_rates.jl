import ..Runtime: prepare_ode_diagnostics

@inline _diagnostic_runtime(bgc) = bgc
@inline _diagnostic_runtime(bgc::NPDPlankton) = bgc.runtime

_selector_name(selector::Symbol) = selector
_selector_name(selector::Type) = selector === Grazing ? :Grazing : nameof(selector)

# Keep selection and symbolic names on the host. Only the numerical terms are
# passed to spatial kernels. The evaluator reads the current model parameters.
struct DiagnosticRates{Names,Selection,Origin}
    selection::Selection
    origin::Origin
end

function DiagnosticRates{Names}(selection, origin) where {Names}
    return DiagnosticRates{Names,typeof(selection),typeof(origin)}(selection, origin)
end
Base.keys(::DiagnosticRates{Names}) where {Names} = Names
Base.length(rates::DiagnosticRates) = length(keys(rates))

@inline function (rates::DiagnosticRates{Names})(bgc, state, aux::Tuple) where {Names}
    bgc = _diagnostic_runtime(bgc)
    rates.origin === nothing ||
        rates.origin === bgc.metadata.process_rates ||
        throw(
            ArgumentError(
                "Prepare diagnostic rates for this model construction before evaluating."
            ),
        )
    return NamedTuple{Names}(_evaluate_diagnostics(rates.selection, bgc, state, aux))
end

function (rates::DiagnosticRates)(bgc, state; auxiliary=(;), t=0)
    source = ode_auxiliary_source(rates.selection.auxiliaries, auxiliary)
    return rates(bgc, state, ode_auxiliary_values(source, t))
end

"""
    diagnostic_terms(bgc, selector; tracer=nothing, specific=false, normalize_by=nothing)
    diagnostic_terms(provider, bgc, selector; tracer=nothing, specific=false, normalize_by=nothing)

Return a nonempty named tuple of output labels to nonempty tuples of scalar terms.
The evaluator sums each label's terms and adds a selector prefix and any normalization suffix.
Return `nothing` when a quantity is unavailable; diagnostic preparation reports an error.

Extend this setup-time hook for a downstream selector type. Reuse, concatenate and
relabel the opaque term tuples returned by existing selections. Custom methods
implement or reject the `tracer`, `specific` and `normalize_by` options explicitly.
The resulting outputs share the local, SciML and field evaluation paths.

For example, define total production across selected phytoplankton classes:

```julia
using Agate: Onyx
using Agate.Diagnostics: NPP, biogeochemical_diagnostics
import Agate.Diagnostics: diagnostic_terms

struct TotalNPP end

function diagnostic_terms(
    bgc, ::Type{TotalNPP}; tracer=nothing, specific=false, normalize_by=nothing
)
    !specific && isnothing(normalize_by) ||
        throw(ArgumentError("TotalNPP sums absolute production rates."))
    outputs = diagnostic_terms(bgc, NPP; tracer)
    return (; total=Tuple(Iterators.flatten(values(outputs))))
end

bgc = Onyx.construct()
rates = biogeochemical_diagnostics(bgc, TotalNPP; tracer=:P)
```

`keys(rates)` is `(:TotalNPP_total,)`.
Sum only compatible inventory units. For individual interactions, select terms from
[`realized_rates`](@ref Agate.Introspection.realized_rates), choosing the intended
inventory explicitly in quota models.

Model families can specialize the three-argument method on their own family type
to define an existing selector. Direct definitions select a provider with
`construct(definition; diagnostic_provider=provider)`. For example, a family with
a separate respiratory process can select its gross reference-inventory loss:

```julia
using Agate.Diagnostics: Respiration, process_terms

function diagnostic_terms(::MyFamily, bgc, ::Type{Respiration}; kwargs...)
    return process_terms(bgc, :respiration;
                         participant=:inventory, quantity=:gross,
                         reference=:plankton, kwargs...)
end
```

Use [`process_terms`](@ref) for analytical normalization and grouped process rates.
Built-in definitions use this same hook and helper. Providers with explicit
`Photosynthesis` or `Respiration` also define `NPP`; otherwise the default NPP proxy
uses light-driven growth. The `nothing` provider supplies the built-in defaults.
Definitions are checked when preparing diagnostics.

Advanced numerical terms follow `term(bgc, positional_inputs)`, with access to current
`bgc.parameters`; spatial kernels supply no host metadata. Such terms must support
their intended CPU, GPU and AD paths. Inputs contain the required tracer values
followed by auxiliary values, each in the model's required order.
"""
function diagnostic_terms(
    bgc, selector; tracer=nothing, specific=false, normalize_by=nothing
)
    bgc = _diagnostic_runtime(bgc)
    return diagnostic_terms(
        bgc.metadata.diagnostic_provider, bgc, selector; tracer, specific, normalize_by
    )
end

function diagnostic_terms(provider, bgc, selector; kwargs...)
    return diagnostic_terms(nothing, bgc, selector; kwargs...)
end

function diagnostic_terms(
    ::Nothing, bgc, selector; tracer=nothing, specific=false, normalize_by=nothing
)
    _validate_normalization(bgc, specific, normalize_by)
    if selector in (Light, NutrientLimitation, Temperature, NutrientResponse, QuotaResponse)
        return _factor_evaluator(
            bgc, selector, tracer, specific || !isnothing(normalize_by)
        )
    end
    return _raw_evaluator(bgc, selector, tracer, specific, normalize_by)
end

"""
    biogeochemical_diagnostics(bgc, selector; tracer=nothing, specific=false, normalize_by=nothing)

Prepare a reusable diagnostic evaluator for online sampling or integration. A tuple
of selectors requests separate named quantities, with the same names as
[`biogeochemical_fields`](@ref). `keys(rates)` gives the output order.

Call `rates(bgc, state; auxiliary, t)` with the original model (or its current
parameterization), complete tracer state and forcing. An `NPDPlankton` adapter
uses its underlying runtime's full tracer and auxiliary layout, including virtual
exchange pools and auxiliary dependencies. Live fields resolve these inputs
automatically. Prepare a new evaluator after reconstructing a model.
Use `diagnostics=rates` in [`ode_problem`](@ref Agate.Runtime.ode_problem)
to integrate these rates as cumulative diagnostic variables.

To sample instantaneous rates during a prognostic-only SciML solve, use
`SavingCallback` from DiffEqCallbacks.jl, for example:

```julia
using DiffEqCallbacks: SavedValues, SavingCallback

initial_rates = rates(bgc, u0; auxiliary, t=first(tspan))
saved = SavedValues(typeof(first(tspan)), typeof(initial_rates))
sample(u, t, integrator) = rates(bgc, u; auxiliary, t)
callback = SavingCallback(sample, saved; saveat=times)
```

Pass `callback` to `solve`. Here `u0`, `tspan` and `auxiliary` are the initial
tracer state, time span and forcing, and `times` contains the desired sampling times.
When using active parameters, replace `bgc` in the sampling function with
`Agate.Runtime.parameterized(bgc, integrator.p; active_parameters)` so that the
callback reads the current parameter values. For a diagnostic-augmented ODE,
pass only the tracer part of `u` to the evaluator.

`tracer` selects realized tracers or groups by symbol, tuple or vector. Exact
tracer names take precedence; select explicit tracer names for ambiguous groups.
Raw processes return signed tracer contributions; `Tendency` includes every selected tracer in
runtime order, including zeros. Standard rates are grouped by reference biomass.
`specific=true` selects analytical rates per unit of the output tracer;
`normalize_by` instead specifies a realized denominator tracer; the options are
mutually exclusive. Factor selectors describe growth factors. Unsupported or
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
    bgc = _diagnostic_runtime(bgc)
    bgc isa Union{AgateBGC,ParameterizedBGC} && !isnothing(bgc.metadata) || throw(
        ArgumentError(
            "Diagnostics require a constructed Agate runtime with host metadata."
        ),
    )
    _validate_normalization(bgc, specific, normalize_by)
    selectors = selector isa Tuple ? selector : (selector,)
    isempty(selectors) && throw(ArgumentError("Select at least one diagnostic."))
    suffix = isnothing(normalize_by) ? (specific ? "_specific" : "") : "_per_$normalize_by"
    names, terms = Symbol[], Any[]
    for quantity in selectors
        d = diagnostic_terms(bgc, quantity; tracer, specific, normalize_by)
        isnothing(d) &&
            throw(ArgumentError("Define $quantity with diagnostic_terms for this model."))
        d isa NamedTuple && !isempty(d) ||
            throw(ArgumentError("diagnostic_terms must return a nonempty NamedTuple."))
        for (label, rate_terms) in pairs(d)
            rate_terms isa Tuple && !isempty(rate_terms) || throw(
                ArgumentError("Diagnostic :$label must contain a nonempty tuple of terms."),
            )
            push!(names, Symbol(_selector_name(quantity), "_", label, suffix))
            push!(terms, rate_terms)
        end
    end
    length(unique(names)) == length(names) ||
        throw(ArgumentError("Duplicate diagnostic names."))
    selection = (;
        terms=Tuple(terms),
        tracers=Val(required_biogeochemical_tracers(bgc)),
        auxiliaries=required_biogeochemical_auxiliary_fields(bgc),
    )
    return DiagnosticRates{Tuple(names)}(selection, _process_rates(bgc))
end

function prepare_ode_diagnostics(bgc, selectors::Union{Type,Symbol,Tuple})
    return prepare_ode_diagnostics(bgc, biogeochemical_diagnostics(bgc, selectors))
end
function prepare_ode_diagnostics(bgc, rates::DiagnosticRates)
    bgc isa Union{AgateBGC,ParameterizedBGC} ||
        throw(ArgumentError("Integrate diagnostics using the underlying Agate runtime."))
    rates.selection.tracers == Val(required_biogeochemical_tracers(bgc)) &&
    rates.selection.auxiliaries == required_biogeochemical_auxiliary_fields(bgc) ||
        throw(ArgumentError("Diagnostic inputs do not match the ODE model."))
    rates.origin === _process_rates(bgc) || throw(
        ArgumentError(
            "Prepare diagnostic rates for this model construction before integrating."
        ),
    )
    # The numerical RHS does not need the host-side provenance.
    return DiagnosticRates{keys(rates)}(rates.selection, nothing)
end
