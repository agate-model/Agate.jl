"""Evaluate one state-specific mortality flux from a shared reference-state intensity."""
@inline process_rate(::LinearMortality, inventory, reference, coefficient) =
    linear_loss(inventory, coefficient)
@inline process_rate(::QuadraticMortality, inventory, reference, coefficient) =
    coefficient * reference * inventory

"""Evaluate a factor from its authoritative semantic operand order.

Compiled factor lowering assembles operands to this contract; direct/compiled parity tests cover
every built-in factor formulation.
"""
function factor_value end

@inline factor_value(::Smith, light, maximum_rate, alpha) =
    smith_light_limitation(light, alpha, maximum_rate)

@inline factor_value(::Geider, light, maximum_rate, alpha, chlorophyll_to_carbon_ratio) =
    geider_light_response(light, alpha, maximum_rate, chlorophyll_to_carbon_ratio)

@inline factor_value(::ExponentialSaturation, light, light_scale) =
    exponential_light_limitation(light, light_scale)

@inline factor_value(::Monod, resource, half_saturation) =
    monod_limitation(resource, half_saturation)

@inline factor_value(::InhibitedMonod, resource, inhibitor, half_saturation, inhibition) =
    inhibited_monod_limitation(resource, inhibitor, half_saturation, inhibition)

"""
    source_weights(law::MultiSourceUptake{N}, args...)

Return a tuple of `N` nonnegative, dimensionless contributions in pool order.
Each unavailable source must contribute zero. Supply the raw contributions
before capping or normalisation. The `N` concentrations are followed by the
parameters in `parameter_requirements(law)` order.
"""
function source_weights end

@inline source_weights(::InhibitedNitrogenUptake, args...) =
    inhibited_nitrogen_weights(args...)

@inline function _source_weights(law::MultiSourceUptake{N}, args...) where {N}
    weights = source_weights(law, args...)
    weights isa NTuple{N,Any} ||
        throw(ArgumentError("source_weights must return one contribution per pool"))
    return weights
end

@inline function factor_value(law::MultiSourceUptake, args...)
    total = sum(_source_weights(law, args...))
    return min(one(total), total)
end

struct SourceShare{I,F}
    formulation::F
end
SourceShare{I}(law::F) where {I,F} = SourceShare{I,F}(law)

@inline function factor_value(share::SourceShare{I}, args...) where {I}
    weights = _source_weights(share.formulation, args...)
    total = sum(weights)
    return total > zero(total) ? weights[I] / total : zero(total)
end

@inline function factor_value(
    ::Parker1993, resource, inhibitor, half_saturation, inhibitor_half_saturation
)
    return parker1993_limitation(
        resource, inhibitor, half_saturation, inhibitor_half_saturation
    )
end

@inline factor_value(::NormalizedDroop, internal, reference, minimum_quota, maximum_quota) =
    normalized_droop_limitation(internal, reference, minimum_quota, maximum_quota)

@inline factor_value(::Liebig, limitations::Tuple) = liebig_minimum(limitations)
@inline factor_value(::FrankTNorm, limitations::Tuple, sharpness) =
    frank_tnorm(limitations; sharpness)

@inline factor_value(::Q10, temperature, q10, reference_temperature) =
    q10_temperature_factor(temperature, q10, reference_temperature)

"""Evaluate the unmodified plankton-growth scale before sibling factors."""
@inline process_rate(::FactorizedGrowth, biomass, maximum_rate) = maximum_rate * biomass

"""
    photoacclimation_rates(law, carbon, chlorophyll, par, effective_par, capacity, parameters...)

Return `(; specific_growth, chlorophyll_tendency)` for a photoacclimation law.
`specific_growth` is gross carbon production per unit carbon per second, including
its limiting value at zero carbon. `chlorophyll_tendency` is the signed change in
pigment concentration per second. It may be nonzero in darkness.

Define a subtype `F <: AbstractFormulation` and implement this method for `law::F`.
Declare extra parameters in argument order with `parameter_requirements(::Photoacclimation{F})`.
Use `parameter_order_constraints` on the same wrapper for ordered bounds.
Growth supplies nonnegative carbon and the capacity after applying all growth
factors to `maximum_rate`. Do not include `maximum_rate` or `product_fraction` in
the extra requirements.
"""
function photoacclimation_rates end

@inline function photoacclimation_rates(
    ::Geider,
    carbon,
    chlorophyll,
    par,
    effective_par,
    capacity,
    alpha,
    minimum_ratio,
    maximum_ratio,
    acclimation_rate,
    minimum_par,
)
    ratio =
        carbon > zero(carbon) ? max(zero(chlorophyll), chlorophyll) / carbon : maximum_ratio
    specific_growth = if capacity > zero(capacity) && par > minimum_par
        capacity * geider_light_response(effective_par, alpha, capacity, ratio)
    else
        zero(capacity)
    end
    absorbed_light = alpha * effective_par
    target_ratio = geider_target_chlorophyll_ratio(
        absorbed_light, capacity, minimum_ratio, maximum_ratio
    )
    chlorophyll_tendency = geider_chlorophyll_synthesis(
        carbon,
        specific_growth * carbon,
        specific_growth,
        absorbed_light;
        current_ratio=ratio,
        target_ratio,
        maximum_ratio,
        acclimation_rate,
    )
    return (; specific_growth, chlorophyll_tendency)
end

# Both inventory rates and the analytic specific rate use the same scientific law.
struct PhotoacclimationRate{Part,F} <: AbstractFormulation
    formulation::F
end
PhotoacclimationRate{Part}(f::F) where {Part,F} = PhotoacclimationRate{Part,F}(f)

@inline function process_rate(
    rate::PhotoacclimationRate{Part},
    factors,
    biomass,
    chlorophyll,
    par,
    effective_par,
    maximum_rate,
    parameters...,
) where {Part}
    carbon = max(zero(biomass), biomass)
    capacity = foldl(*, factors; init=maximum_rate)
    rates = photoacclimation_rates(
        rate.formulation, carbon, chlorophyll, par, effective_par, capacity, parameters...
    )
    return Part === :carbon ? rates.specific_growth * carbon : getproperty(rates, Part)
end

"""Evaluate one quota-regulated external nutrient uptake rate."""
@inline function process_rate(
    ::QuotaRegulatedMonod,
    resource,
    internal,
    reference,
    maximum_rate,
    half_saturation,
    minimum_quota,
    maximum_quota,
    hill,
)
    return maximum_rate *
           reference *
           monod_limitation(resource, half_saturation) *
           quota_uptake_regulation(internal, reference, minimum_quota, maximum_quota, hill)
end

"""Evaluate prey consumption for one linear grazing interaction."""
@inline process_rate(::LinearGrazing, inventory, consumer, rate, palatability) =
    linear_predation_loss(inventory, consumer, rate, palatability)

"""Evaluate one Ivlev-grazing loss through the shared living-prey routing contract."""
@inline process_rate(
    ::IvlevGrazing,
    inventory,
    consumer,
    maximum_rate,
    ivlev_coefficient,
    palatability,
    total_palatable_biomass,
) = ivlev_predation_loss(
    inventory,
    consumer,
    maximum_rate,
    ivlev_coefficient,
    palatability,
    total_palatable_biomass,
)

"""Evaluate one substrate uptake rate from a shared heterotrophic consumer capacity."""
@inline function process_rate(
    ::HeterotrophicConsumption,
    resource,
    consumer,
    maximum_rate,
    half_saturation,
    substrate_preference,
    total_substrate_availability,
)
    substrate_availability = substrate_preference * resource / half_saturation
    return maximum_rate * consumer * substrate_availability /
           (one(total_substrate_availability) + total_substrate_availability)
end

"""Evaluate proportional loss of one prey state from a shared consumer grazing capacity."""
@inline process_rate(
    ::PreferentialGrazing,
    inventory,
    consumer,
    maximum_rate,
    half_saturation,
    palatability,
    total_palatable_biomass,
) = proportional_predation_loss(
    inventory,
    consumer,
    maximum_rate,
    half_saturation,
    palatability,
    total_palatable_biomass,
)

"""Evaluate switching loss of one prey state from a shared consumer grazing capacity."""
@inline process_rate(
    formulation::PreferentialGrazing,
    inventory,
    reference,
    consumer,
    maximum_rate,
    half_saturation,
    palatability,
    total_palatable_biomass,
    switching_weight_sum,
) = switching_predation_loss(
    inventory,
    reference,
    consumer,
    maximum_rate,
    half_saturation,
    palatability,
    total_palatable_biomass,
    switching_weight_sum,
    formulation.switching_exponent,
)

"""Evaluate one linear source remineralization rate."""
@inline process_rate(::LinearRemineralization, source, coefficient) =
    linear_remineralization(source, coefficient)
