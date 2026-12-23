"""
    specific_rate_roles(formulation)

Return the participant roles for which a formulation defines an analytic specific
rate. Custom formulations can extend this and `process_specific_rate` using the
same operand order as `process_rate`. The default is no specific rates.
"""
specific_rate_roles(::Any) = ()
function specific_rate_roles(
    ::Union{FactorizedGrowth,PhotoacclimationRate{:carbon},QuotaRegulatedMonod}
)
    return (:plankton,)
end
function specific_rate_roles(::Union{LinearMortality,QuadraticMortality,ThresholdMortality})
    return (:inventory,)
end
specific_rate_roles(::ConsumptionFormulation) = (:inventory, :consumer)
specific_rate_roles(::LinearRemineralization) = (:source,)

"""
    process_specific_rate(formulation, ::Val{Role}, operands...)

Evaluate the unweighted process rate per unit of the specified participant, using
its original operands. Multiplicative process factors and routed tracer weights
are applied separately by the compiler. Implement an analytic rate factor rather
than dividing by the participant's current biomass.
"""
function process_specific_rate end

@inline process_specific_rate(f::FactorizedGrowth, ::Val{:plankton}, biomass, maximum) =
    process_rate(f, one(biomass), maximum)

@inline process_specific_rate(
    rate::PhotoacclimationRate{:carbon}, ::Val{:plankton}, args...
) = process_rate(PhotoacclimationRate{:specific_growth}(rate.formulation), args...)

@inline process_specific_rate(
    f::Union{LinearMortality,QuadraticMortality,ThresholdMortality},
    ::Val{:inventory},
    inventory,
    reference,
    parameters...,
) = process_rate(f, one(inventory), reference, parameters...)

@inline process_specific_rate(f::LinearRemineralization, ::Val{:source}, source, rate) =
    process_rate(f, one(source), rate)

@inline process_specific_rate(
    f::Union{LinearGrazing,HeterotrophicConsumption},
    ::Val{:inventory},
    inventory,
    consumer,
    args...,
) = process_rate(f, one(inventory), consumer, args...)
@inline process_specific_rate(
    f::ConsumptionFormulation, ::Val{:consumer}, inventory, consumer, args...
) = process_rate(f, inventory, one(consumer), args...)

@inline function process_specific_rate(
    f::IvlevGrazing,
    ::Val{:inventory},
    inventory,
    consumer,
    maximum_rate,
    ivlev_coefficient,
    palatability,
    total_palatable_biomass,
)
    return maximum_rate *
           consumer *
           palatability *
           _ivlev_saturation_ratio(total_palatable_biomass, ivlev_coefficient)
end

@inline function process_specific_rate(
    f::PreferentialGrazing,
    ::Val{:inventory},
    inventory,
    consumer,
    maximum,
    half,
    palatability,
    total,
)
    # If both denominator terms vanish, a nonzero numerator has no finite limit.
    if iszero(half) && iszero(total)
        numerator = maximum * palatability * consumer
        return iszero(numerator) ? zero(numerator) : oftype(numerator, NaN)
    end
    return process_rate(f, one(inventory), consumer, maximum, half, palatability, total)
end

@inline function process_specific_rate(
    f::PreferentialGrazing,
    ::Val{:inventory},
    inventory,
    reference,
    consumer,
    maximum,
    half,
    palatability,
    total,
    switching_sum,
)
    if iszero(reference) && iszero(total)
        # Focal-prey invasion limit with all other prey held at zero. At K=0
        # this is singular unless the numerator vanishes.
        numerator = maximum * palatability * consumer
        iszero(numerator) && return zero(numerator)
        return iszero(half) ? oftype(numerator, NaN) : numerator / half
    end
    return process_rate(
        f,
        one(inventory),
        reference,
        consumer,
        maximum,
        half,
        palatability,
        total,
        switching_sum,
    )
end

@inline process_specific_rate(
    f::PreferentialGrazing,
    ::Val{:consumer},
    inventory,
    reference,
    consumer,
    maximum,
    half,
    palatability,
    total,
    switching_sum,
) = process_rate(
    f,
    inventory,
    reference,
    one(consumer),
    maximum,
    half,
    palatability,
    total,
    switching_sum,
)

@inline function process_specific_rate(
    ::QuotaRegulatedMonod,
    ::Val{:plankton},
    resource,
    internal,
    reference,
    maximum,
    half,
    minimum_quota,
    maximum_quota,
    hill,
)
    # Preserve the original quota, including the model's absent-biomass convention.
    return maximum *
           monod_limitation(resource, half) *
           quota_uptake_regulation(internal, reference, minimum_quota, maximum_quota, hill)
end
