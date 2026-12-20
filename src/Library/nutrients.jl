"""Nutrient-limitation and quota-regulation kernels."""

module Nutrients

export monod_limitation, inhibited_monod_limitation, liebig_minimum, frank_tnorm
export parker1993_limitation, inhibited_nitrogen_weights
export normalized_droop_limitation, quota_uptake_regulation

"""
    monod_limitation(R, K)

Return Monod nutrient limitation:

```math
M(R) = \\frac{R}{K + R}.
```

`R` is the resource concentration and `K` is its half-saturation concentration.
The indeterminate `R == K == 0` case returns zero.

The saturation response follows [Monod (1949)](@cite Monod1949).
"""
@inline function monod_limitation(R, K)
    K == zero(K) && R == zero(R) && return zero(R)
    return R / (K + R)
end

"""
    inhibited_monod_limitation(resource, inhibitor, half_saturation, inhibition)

Return a Monod resource response multiplied by exponential inhibition:

```math
M(R, I) = \\frac{R}{K_R + R}\\exp(-\\psi I).
```

`R` is the resource concentration, `I` is the inhibitor concentration,
`K_R` is the resource half-saturation concentration, and ``\\psi`` is the
inhibition coefficient.

The resource-saturation term follows [Monod (1949)](@cite Monod1949); exponential
inhibition is an additional multiplicative response.
"""
@inline inhibited_monod_limitation(resource, inhibitor, half_saturation, inhibition) =
    monod_limitation(resource, half_saturation) * exp(-inhibition * inhibitor)

"""
    inhibited_nitrogen_weights(ammonium, nitrite, nitrate, ammonium_half_saturation,
                               oxidised_half_saturation, inhibition)

Return the dimensionless contributions of ammonium, nitrite and nitrate to
nitrogen limitation, in that order. Ammonium follows Monod kinetics and
exponentially inhibits uptake of both oxidised sources.

```math
\\begin{aligned}
w_{\\mathrm{NH}_4} &= \\frac{\\mathrm{NH}_4}{\\mathrm{NH}_4 + K_A}, \\\\
w_{\\mathrm{NO}_2} &= \\frac{\\mathrm{NO}_2}{\\mathrm{NO}_2 + \\mathrm{NO}_3 + K_{\\mathrm{ox}}}
    \\exp(-\\sigma \\mathrm{NH}_4), \\\\
w_{\\mathrm{NO}_3} &= \\frac{\\mathrm{NO}_3}{\\mathrm{NO}_2 + \\mathrm{NO}_3 + K_{\\mathrm{ox}}}
    \\exp(-\\sigma \\mathrm{NH}_4).
\\end{aligned}
```

``K_A`` is `ammonium_half_saturation` and ``K_{\\mathrm{ox}}`` is the shared
`oxidised_half_saturation`. Both must be positive. The inhibition coefficient
``\\sigma`` is `inhibition` in inverse concentration units. Negative concentrations
count as zero.

The function returns the raw weights. For ``S = \\sum_i w_i``, `MultiSourceUptake`
uses ``\\min(1, S)`` as the nitrogen limitation factor. `Growth` allocates total
nitrogen demand ``U_N`` using the uncapped sum, so ``U_i = U_N w_i / S`` when
``S > 0``. All withdrawals are zero when ``S = 0``.

This is the [Darwin3 nitrogen response](https://darwin3.readthedocs.io/en/latest/phys_pkgs/darwin_uptake.html)
without a nitrogen quota, with all three sources enabled and `combNO = 1`.
"""
@inline function inhibited_nitrogen_weights(
    ammonium,
    nitrite,
    nitrate,
    ammonium_half_saturation,
    oxidised_half_saturation,
    inhibition,
)
    ammonium = max(zero(ammonium), ammonium)
    nitrite = max(zero(nitrite), nitrite)
    nitrate = max(zero(nitrate), nitrate)
    ammonium_limitation = monod_limitation(ammonium, ammonium_half_saturation)
    oxidised_nitrogen_scale =
        exp(-inhibition * ammonium) / (nitrite + nitrate + oxidised_half_saturation)
    return (
        ammonium_limitation,
        nitrite * oxidised_nitrogen_scale,
        nitrate * oxidised_nitrogen_scale,
    )
end

"""
    parker1993_limitation(resource, inhibitor, half_saturation, inhibitor_half_saturation)

Return the Parker (1993) hyperbolically inhibited Monod response:

```math
M(R, I) = \\frac{R}{K_R + R}\\frac{K_I}{K_I + I}.
```

`R` and `I` are resource and inhibitor concentrations, and `K_R` and `K_I`
are their respective half-saturation concentrations.

The inhibited uptake response follows [Parker (1993)](@cite Parker1993).
"""
@inline function parker1993_limitation(
    resource, inhibitor, half_saturation, inhibitor_half_saturation
)
    return monod_limitation(resource, half_saturation) *
           (inhibitor_half_saturation / (inhibitor_half_saturation + inhibitor))
end

"""
    liebig_minimum(a, b, rest...)
    liebig_minimum(values::NTuple)

Combine limitation factors by Liebig's minimum:

```math
L(f_1, \\ldots, f_n) = \\min(f_1, \\ldots, f_n).
```

NaN propagation is preserved.

For the historical attribution of Liebig's law of the minimum, see
[van der Ploeg et al. (1999)](@cite VanDerPloeg1999).
"""
@inline function liebig_minimum(a, b)
    minimum_value = ifelse(a < b, a, b)
    return ifelse(isnan(a) | isnan(b), a + b, minimum_value)
end

@inline liebig_minimum(a, b, c, rest...) = liebig_minimum(liebig_minimum(a, b), c, rest...)

@inline function liebig_minimum(values::Tuple{Vararg{Any,N}}) where {N}
    result = values[1]
    @inbounds for i in 2:N
        result = liebig_minimum(result, values[i])
    end
    return result
end

const DEFAULT_FRANK_SHARPNESS = 50

@inline function _frank_tnorm_pair(a, b, sharpness)
    s = oftype(one(a + b), sharpness)
    a_is_min = a < b
    m = ifelse(a_is_min, a, b)
    M = ifelse(a_is_min, b, a)
    one_m = one(m)

    # Cancel equal terms first so exhausted sources give exactly zero growth.
    numerator = one_m + (exp(-s * (M - m)) - exp(-s * M)) - exp(-s * (one_m - m))
    denominator = one_m - exp(-s)
    result = m - log(numerator / denominator) / s

    return ifelse(isnan(a) | isnan(b), a + b, result)
end

"""
    frank_tnorm(a, b, rest...; sharpness = 50)
    frank_tnorm(values::NTuple; sharpness = 50)

Return a differentiable Frank t-norm for combining normalized limitation
factors. For two inputs ``a,b\\in[0,1]``:

```math
\\begin{aligned}
q &= \\exp(-s), \\\\
F_s(a,b) &=
\\frac{\\log\\left[1 + \\dfrac{(q^a-1)(q^b-1)}{q-1}\\right]}{\\log q}.
\\end{aligned}
```

``s>0`` is `sharpness` (default 50). Larger values approach
`liebig_minimum(a, b)`. The implementation uses an algebraically equivalent
expression for numerical stability. More than two factors are combined
successively. One is the neutral element and zero is absorbing. Finite
sharpness smooths the minimum; combining several similar factors can produce
a value below their hard minimum.

The Frank t-norm family is described by [Frank (1979)](@cite Frank1979).

!!! note "Domain"
    The inputs are normalized limitation factors in ``[0,1]``. The sharpness
    parameter must satisfy ``s>0``.
"""
@inline frank_tnorm(a, b; sharpness=DEFAULT_FRANK_SHARPNESS) =
    _frank_tnorm_pair(a, b, sharpness)

@inline frank_tnorm(a, b, c, rest...; sharpness=DEFAULT_FRANK_SHARPNESS) =
    frank_tnorm((a, b, c, rest...); sharpness)

@inline function frank_tnorm(
    values::Tuple{Vararg{Any,N}}; sharpness=DEFAULT_FRANK_SHARPNESS
) where {N}
    result = values[1]
    @inbounds for i in 2:N
        result = _frank_tnorm_pair(result, values[i], sharpness)
    end
    return result
end

"""
    normalized_droop_limitation(internal, reference, minimum_quota, maximum_quota)

Return normalized Droop growth limitation from an internal nutrient quota:

```math
q = \\frac{Q}{B},\\qquad
D(q) =
\\begin{cases}
0, & q \\le q_{\\min}, \\\\
\\displaystyle\\frac{1 - q_{\\min}/q}{1 - q_{\\min}/q_{\\max}},
   & q_{\\min} < q < q_{\\max}, \\\\
1, & q \\ge q_{\\max}.
\\end{cases}
```

``Q`` is `internal`, ``B`` is the reference biomass, and
``q_{\\min}`` and ``q_{\\max}`` are the minimum and maximum quotas.
The response is zero when the reference biomass is zero.

The normalized quota-growth response is adapted from [Droop (1973)](@cite Droop1973).

!!! note "Domain"
    The quota bounds must satisfy ``0<q_{\\min}<q_{\\max}``, as validated
    during model construction.
"""
@inline function normalized_droop_limitation(
    internal, reference, minimum_quota, maximum_quota
)
    reference > zero(reference) || return zero(internal + reference)
    quota = internal / reference
    quota > minimum_quota || return zero(quota)
    quota >= maximum_quota && return one(quota)
    response =
        (one(quota) - minimum_quota / quota) / (one(quota) - minimum_quota / maximum_quota)
    return min(one(response), max(zero(response), response))
end

"""
    quota_uptake_regulation(internal, reference, minimum_quota, maximum_quota, hill)

Return the bounded cellular-capacity factor for external nutrient uptake:

```math
q = \\frac{Q}{B},\\qquad
U(q) =
\\begin{cases}
1, & q \\le q_{\\min}, \\\\
\\displaystyle 1 -
\\left(\\frac{q - q_{\\min}}{q_{\\max} - q_{\\min}}\\right)^h,
   & q_{\\min} < q < q_{\\max}, \\\\
0, & q \\ge q_{\\max}.
\\end{cases}
```

``Q`` is `internal`, ``B`` is the reference biomass,
``q_{\\min}`` and ``q_{\\max}`` are the quota bounds, and ``h`` is `hill`.
The response is zero when the reference biomass is zero.

This uptake-capacity response complements the cellular-quota framework of
[Droop (1973)](@cite Droop1973).

!!! note "Domain"
    The quota bounds must satisfy ``0<q_{\\min}<q_{\\max}`` and the Hill
    exponent must satisfy ``h>0``. Agate validates these parameters.
"""
@inline function quota_uptake_regulation(
    internal, reference, minimum_quota, maximum_quota, hill
)
    reference > zero(reference) || return zero(internal + reference)
    quota = internal / reference
    quota <= minimum_quota && return one(quota)
    quota >= maximum_quota && return zero(quota)
    normalized = (quota - minimum_quota) / (maximum_quota - minimum_quota)
    response = one(normalized) - normalized^hill
    return min(one(response), max(zero(response), response))
end

end # module
