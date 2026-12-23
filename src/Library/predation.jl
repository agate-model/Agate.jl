"""Predation and grazing kernels."""
module Predation

export holling_type_ii,
    linear_predation_loss,
    ivlev_predation_loss,
    proportional_predation_loss,
    switching_predation_loss

"""
    holling_type_ii(P, K)

Return the Holling type-II saturating response [Holling (1959)](@cite Holling1959):

```math
H(P) = \\frac{P}{K + P}.
```

`P` is prey concentration and `K` is the half-saturation concentration.
The indeterminate `P == K == 0` case returns zero.

"""
@inline function holling_type_ii(P, K)
    K == zero(K) && P == zero(P) && return zero(P)
    return P / (K + P)
end

"""
    linear_predation_loss(inventory, consumer, grazing_rate, palatability)

Return prey consumption proportional to prey and consumer biomass:

```math
C = g\\,p\\,R\\,Z.
```

`R` is prey biomass, `Z` is consumer biomass, `g` is the grazing coefficient,
and `p` is prey palatability.
"""
@inline linear_predation_loss(inventory, consumer, grazing_rate, palatability) =
    grazing_rate * palatability * inventory * consumer

"""
    ivlev_predation_loss(inventory, consumer, maximum_rate, ivlev_coefficient,
                         palatability, total_palatable_biomass)

Ivlev grazing distributed among eligible living prey:

```math
C_i = g_{\\max} Z\\,p_i R_i\\,
      \\frac{1 - \\exp(-\\lambda A)}{A},
\\qquad A = \\sum_j p_j R_j.
```

The ratio has the continuous limit ``\\lambda`` at ``A=0``. `expm1`
preserves precision at low prey abundance. For a single prey with unit
palatability, the formula reduces to ``g_{\\max} Z (1 - e^{-\\lambda P})``.
"""
@inline _ivlev_saturation_ratio(total, coefficient) =
    iszero(total) ? coefficient : -expm1(-coefficient * total) / total

@inline function ivlev_predation_loss(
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
           inventory *
           _ivlev_saturation_ratio(total_palatable_biomass, ivlev_coefficient)
end

"""
    proportional_predation_loss(
        inventory, consumer, maximum_grazing_rate, half_saturation,
        palatability, total_palatable_biomass[, minimum_prey]
    )

Return consumption of prey ``i`` when a consumer has a shared ingestion
capacity across available prey:

```math
\\begin{aligned}
C_i &= g_{\\max}Z\\,\\frac{p_iR_i}{K + A}, \\\\
A &= \\sum_j p_jR_j.
\\end{aligned}
```

``R_i`` is `inventory`, ``Z`` is `consumer`, ``p_i`` is `palatability`,
``K`` is `half_saturation`, and ``g_{\\max}`` is `maximum_grazing_rate`.
`total_palatable_biomass` supplies ``A`` across all eligible prey.

With a threshold `minimum_prey` ``m``, consumption is zero for ``A \\le m``.
Above the threshold, the available food ``A-m`` affects saturation alone.

```math
C_i = g_{\\max} Z \\frac{A-m}{K+A-m} \\frac{p_i R_i}{A}.
```

The response combines Holling type-II saturation
[Holling (1959)](@cite Holling1959) with preference-weighted prey allocation.
For an early quantitative treatment of selective predation among multiple prey,
see [Chesson (1978)](@cite Chesson1978).
"""
@inline function proportional_predation_loss(
    inventory,
    consumer,
    maximum_grazing_rate,
    half_saturation,
    palatability,
    total_palatable_biomass,
    minimum_prey=nothing,
)
    if !isnothing(minimum_prey)
        available = total_palatable_biomass - minimum_prey
        available <= zero(available) &&
            return zero(maximum_grazing_rate * inventory * consumer * available)
        saturation = holling_type_ii(available, half_saturation)
        return maximum_grazing_rate * consumer * saturation * palatability * inventory /
               total_palatable_biomass
    end
    half_saturation == zero(half_saturation) &&
        total_palatable_biomass == zero(total_palatable_biomass) &&
        return zero(maximum_grazing_rate * inventory * consumer)
    return maximum_grazing_rate * palatability * inventory /
           (half_saturation + total_palatable_biomass) * consumer
end

"""
    switching_predation_loss(
        inventory, reference_inventory, consumer, maximum_grazing_rate,
        half_saturation, palatability, total_palatable_biomass,
        switching_weight_sum, switching_exponent[, minimum_prey]
    )

Return prey consumption with preferential switching among prey types:

```math
\\begin{aligned}
C_i &= g_{\\max}Z\\,\\frac{A}{K+A}
       \\frac{(p_iR_i)^n}{W}\\,\\frac{B_i}{R_i}, \\\\
A &= \\sum_j p_jR_j,\\qquad
W = \\sum_j(p_jR_j)^n.
\\end{aligned}
```

``R_i`` is `reference_inventory`, ``B_i`` is `inventory`, ``Z`` is `consumer`,
``p_i`` is `palatability`, and ``n`` is `switching_exponent`.
``g_{\\max}`` and ``K`` are the maximum ingestion rate and half-saturation
concentration. `total_palatable_biomass` supplies ``A`` and
`switching_weight_sum` supplies ``W``.
The rate is zero when ``R_i=0`` or ``W=0``. The switching exponent ``n``
is a positive integer. Palatability ``p_i`` is a nonnegative weight, rather
than a probability, so it need not lie in ``[0,1]``.

An optional `minimum_prey` threshold reduces the total biomass in the
saturation term, leaving the switching weights unchanged. Consumption
vanishes at and below the threshold.

The nonlinear allocation represents prey switching towards more abundant prey.
Early treatments include [Murdoch (1969)](@cite Murdoch1969) and the
mathematical predator-prey model of [Tansky (1978)](@cite Tansky1978).
"""
@inline function switching_predation_loss(
    inventory,
    reference_inventory,
    consumer,
    maximum_grazing_rate,
    half_saturation,
    palatability,
    total_palatable_biomass,
    switching_weight_sum,
    switching_exponent,
    minimum_prey=nothing,
)
    reference_inventory == zero(reference_inventory) &&
        return zero(maximum_grazing_rate * inventory * consumer)
    available = if isnothing(minimum_prey)
        total_palatable_biomass
    else
        max(zero(total_palatable_biomass), total_palatable_biomass - minimum_prey)
    end
    saturation = holling_type_ii(available, half_saturation)
    switching_weight_sum == zero(switching_weight_sum) &&
        return zero(maximum_grazing_rate * inventory * consumer)
    allocation =
        (palatability * reference_inventory)^switching_exponent / switching_weight_sum
    return maximum_grazing_rate * consumer * saturation * allocation * inventory /
           reference_inventory
end

end # module
