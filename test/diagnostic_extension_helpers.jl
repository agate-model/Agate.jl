module DiagnosticMetrics
using Agate.Components: Pool, Plankton
using Agate.Construction: construct
using Agate.Parameters: Parameter
using Agate.Processes: ModelDefinition, NutrientUptake, QuotaRegulatedMonod
using Agate.Introspection: tracer_names, plankton_diameters
import Agate.Diagnostics: diagnostic_terms

export FRatio, TotalBiomass, MeanSize, Uptake, metric_model, metric_state

struct FRatio end
struct TotalBiomass end
struct MeanSize end
struct Uptake end

# This model has two carbon/nitrogen plankton classes. Its scientific metrics
# explicitly select the inventory appropriate to each quantity.
const carbon = (:P_1_carbon, :P_2_carbon)
const nitrogen = (:P_1_nitrogen, :P_2_nitrogen)

function absolute_community(; tracer=nothing, specific=false, normalize_by=nothing)
    return isnothing(tracer) && !specific && isnothing(normalize_by) ||
           throw(ArgumentError("This definition returns an absolute community quantity."))
end

function uptake_terms(bgc)
    return map((:nitrate_uptake, :ammonium_uptake)) do process
        outputs = diagnostic_terms(bgc, process; tracer=nitrogen)
        return Tuple(Iterators.flatten(values(outputs)))
    end
end

function diagnostic_terms(bgc, ::Type{FRatio}; kwargs...)
    absolute_community(; kwargs...)
    nitrate, ammonium = uptake_terms(bgc)
    function ratio(model, inputs)
        a = sum(term -> term(model, inputs), nitrate)
        b = sum(term -> term(model, inputs), ammonium)
        return iszero(a + b) ? oftype(a + b, NaN) : a / (a + b)
    end
    return (; community=(ratio,))
end

function carbon_indices(bgc)
    names = tracer_names(bgc)
    return map(carbon) do name
        i = findfirst(==(name), names)
        isnothing(i) && throw(ArgumentError("Missing carbon tracer :$name."))
        return i
    end
end

function diagnostic_terms(bgc, ::Type{TotalBiomass}; kwargs...)
    absolute_community(; kwargs...)
    indices = carbon_indices(bgc)
    return (; community=((model, inputs) -> sum(map(i -> inputs[i], indices)),))
end

function diagnostic_terms(bgc, ::Type{MeanSize}; kwargs...)
    absolute_community(; kwargs...)
    indices, diameters = carbon_indices(bgc), Tuple(plankton_diameters(bgc))
    length(indices) == length(diameters) ||
        throw(DimensionMismatch("Expected two size classes."))
    logarithms = map(log, diameters)
    function mean_size(model, inputs)
        biomass = map(i -> inputs[i], indices)
        total = sum(biomass)
        return iszero(total) ? oftype(total, NaN) : exp(sum(biomass .* logarithms) / total)
    end
    return (; community=(mean_size,))
end

# Retaining numerator and denominator rates enables the ratio of time-integrals.
function diagnostic_terms(bgc, ::Type{Uptake}; kwargs...)
    absolute_community(; kwargs...)
    nitrate, ammonium = uptake_terms(bgc)
    return (; nitrate, ammonium)
end

function metric_model(; grid=nothing, scalar_type=nothing)
    components = (
        NO3=Pool(:nitrogen),
        NH4=Pool(:nitrogen),
        P=Plankton(;
            states=(carbon=:carbon, nitrogen=:nitrogen),
            reference_state=:carbon,
            size_structure=[2.0, 8.0],
        ),
    )
    uptake(resource, maximum) = NutrientUptake(
        QuotaRegulatedMonod();
        plankton=:P,
        target_state=:nitrogen,
        resource,
        bindings=(
            maximum_rate=maximum,
            half_saturation=:half,
            minimum_quota=:qmin,
            maximum_quota=:qmax,
            hill=:hill,
        ),
    )
    processes = (
        nitrate_uptake=uptake(:NO3, :maximum_no3),
        ammonium_uptake=uptake(:NH4, :maximum_nh4),
    )
    parameters = (
        maximum_no3=Parameter(0.2),
        maximum_nh4=Parameter(0.1),
        half=Parameter(1.0),
        qmin=Parameter(0.05),
        qmax=Parameter(0.2),
        hill=Parameter(2.0),
    )
    return construct(
        ModelDefinition(; components, processes, parameters); grid, scalar_type
    )
end

function metric_state(::Type{T}=Float64) where {T<:AbstractFloat}
    return (
        NO3=T(1),
        NH4=T(1),
        P_1_carbon=T(1),
        P_1_nitrogen=T(0.1),
        P_2_carbon=T(3),
        P_2_nitrogen=T(0.3),
    )
end
end
