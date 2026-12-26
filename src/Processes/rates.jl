"""Evaluate one state-specific mortality flux from a shared reference-state intensity."""
@inline process_rate(::LinearMortality, inventory, reference, coefficient) =
    linear_loss(inventory, coefficient)
@inline process_rate(::QuadraticMortality, inventory, reference, coefficient) =
    coefficient * reference * inventory
@inline function process_rate(
    f::BuiltinMortality, inventory, reference, coefficient, minimum_biomass
)
    excess = reference - minimum_biomass
    excess > zero(excess) || return zero(inventory * coefficient * excess)
    available = inventory * (excess / reference)
    return process_rate(f, available, excess, coefficient)
end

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

@inline factor_value(::LinearInhibition, light, light_threshold) =
    linear_light_inhibition(light, light_threshold)

@inline factor_value(::LinearSaturation, light, light_threshold) =
    linear_light_saturation(light, light_threshold)

@inline factor_value(::Monod, resource, half_saturation) =
    monod_limitation(resource, half_saturation)

@inline factor_value(::Wroblewski1977, resource, inhibitor, half_saturation, inhibition) =
    wroblewski1977_limitation(resource, inhibitor, half_saturation, inhibition)

"""
    source_limitations(law::MultiSourceUptake{N}, args...)

Return a tuple of `N` nonnegative, dimensionless contributions in pool order.
Each unavailable source must contribute zero. Supply the raw contributions
before capping or normalisation. The `N` concentrations are followed by the
parameters in `parameter_requirements(law)` order.
"""
function source_limitations end

@inline _available(x) = max(zero(x), x)

@inline function factor_value(group::SourceGroup{1,Monod}, resource, half_saturation)
    return (factor_value(group.law, _available(resource), half_saturation),)
end

@inline function factor_value(
    group::SourceGroup{N,<:Union{Wroblewski1977,Parker1993}}, args...
) where {N}
    pools = ntuple(i -> _available(args[i]), Val(N))
    inhibitor = _available(args[N + 1])
    resource = N == 1 ? only(pools) : pools
    result = factor_value(group.law, resource, inhibitor, args[N + 2], args[N + 3])
    return N == 1 ? (result,) : result
end

@inline function factor_value(group::SourceGroup{N,<:MultiSourceUptake}, args...) where {N}
    return _source_limitations(group.law, args...)
end

# Flatten in the same order as _source_pools, before capping or allocating.
@inline function _source_limitations(::CappedSum, groups::Tuple)
    return foldl((a, b) -> (a..., b...), groups; init=())
end

@inline function _source_limitations(law::MultiSourceUptake{N}, args...) where {N}
    limitations = source_limitations(law, args...)
    limitations isa NTuple{N,Any} ||
        throw(ArgumentError("source_limitations must return one contribution per pool"))
    return limitations
end

@inline function factor_value(law::Union{MultiSourceUptake,CappedSum}, args...)
    total = sum(_source_limitations(law, args...))
    return min(one(total), total)
end

struct SourceShare{I,F}
    formulation::F
end
SourceShare{I}(law::F) where {I,F} = SourceShare{I,F}(law)

@inline function factor_value(share::SourceShare{I}, args...) where {I}
    limitations = _source_limitations(share.formulation, args...)
    total = sum(limitations)
    return total > zero(total) ? limitations[I] / total : zero(total)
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

# Express the ceiling on the gross basis so the usual routes share one flux.
@inline function factor_value(
    ::LinearGrowthLimit,
    factors::Tuple,
    maximum_rate,
    resource,
    coefficient,
    resource_yield,
    retained=one(maximum_rate),
)
    potential = foldl(*, factors; init=maximum_rate)
    supported = resource_yield * linear_uptake(resource, coefficient)
    iszero(SciMLBase.value(retained)) && return zero(potential * supported * retained)
    return liebig_minimum(potential, supported / retained)
end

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
    minimum_prey=nothing,
) = proportional_predation_loss(
    inventory,
    consumer,
    maximum_rate,
    half_saturation,
    palatability,
    total_palatable_biomass,
    minimum_prey,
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
    minimum_prey=nothing,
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
    minimum_prey,
)

@inline process_rate(::LinearLoss, source, rate) = linear_loss(source, rate)

@inline function process_rate(
    ::ParticleScavenging,
    source,
    particles,
    rate,
    exponent,
    ligand,
    stability,
    maximum_free=nothing,
)
    free = free_metal_concentration(source, ligand, stability)
    available = isnothing(maximum_free) ? free : min(free, maximum_free)
    return particle_scavenging(available, particles, rate, exponent)
end

# A discrete adjustment returns the new concentration in a single application.
@inline function adjusted_value(::FreeMetalCap, total, ligand, stability, maximum_free)
    free = free_metal_concentration(total, ligand, stability)
    free <= maximum_free && return total
    # Evaluate the original bound inventory directly to avoid cancellation at low ligand.
    activity = stability * free
    bound = ligand * (activity / (one(activity) + activity))
    return min(total, bound + maximum_free)
end

"""Evaluate one linear source remineralization rate."""
@inline process_rate(::LinearRemineralization, source, coefficient) =
    linear_remineralization(source, coefficient)
