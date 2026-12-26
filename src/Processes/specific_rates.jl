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
specific_rate_roles(::BuiltinMortality) = (:inventory,)
specific_rate_roles(::ConsumptionFormulation) = (:inventory, :consumer)
function specific_rate_roles(::Union{LinearRemineralization,LinearLoss,ParticleScavenging})
    return (:source,)
end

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
    f::BuiltinMortality, ::Val{:inventory}, inventory, reference, parameters...
) = process_rate(f, one(inventory), reference, parameters...)

@inline process_specific_rate(
    f::Union{LinearRemineralization,LinearLoss}, ::Val{:source}, source, rate
) = process_rate(f, one(source), rate)

@inline function process_specific_rate(
    ::ParticleScavenging,
    ::Val{:source},
    source,
    particles,
    rate,
    exponent,
    ligand,
    stability,
    maximum_free=nothing,
)
    free = free_metal_concentration(source, ligand, stability)
    # The equilibrium free fraction has a finite limit even in an empty pool.
    fraction =
        if source < zero(source) || (!isnothing(maximum_free) && iszero(maximum_free))
            zero(free)
        elseif !isnothing(maximum_free) && free > maximum_free
            maximum_free / source
        else
            inv(one(free) + stability * ligand / (one(free) + stability * free))
        end
    return particle_scavenging(fraction, particles, rate, exponent)
end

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

# Focal-prey invasion limit with all other prey held at zero.
@inline function _grazing_invasion_limit(
    consumer, maximum, half, palatability, minimum_prey
)
    numerator = maximum * palatability * consumer
    !isnothing(minimum_prey) && minimum_prey > zero(minimum_prey) && return zero(numerator)
    iszero(numerator) && return zero(numerator)
    return iszero(half) ? oftype(numerator, NaN) : numerator / half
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
    minimum_prey=nothing,
)
    if iszero(total) && (iszero(half) || !isnothing(minimum_prey))
        return _grazing_invasion_limit(consumer, maximum, half, palatability, minimum_prey)
    end
    return process_rate(
        f, one(inventory), consumer, maximum, half, palatability, total, minimum_prey
    )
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
    minimum_prey=nothing,
)
    if iszero(reference) && iszero(total)
        return _grazing_invasion_limit(consumer, maximum, half, palatability, minimum_prey)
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
        minimum_prey,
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
    minimum_prey=nothing,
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
    minimum_prey,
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
