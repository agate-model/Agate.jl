"""Light responses and chlorophyll photoacclimation."""
module Light

export linear_light_inhibition, linear_light_saturation
export smith_light_limitation, exponential_light_limitation
export geider_light_response, geider_target_chlorophyll_ratio, geider_chlorophyll_synthesis

"""
    linear_light_inhibition(PAR, light_threshold)

Return the fraction of a process rate remaining under linear light inhibition.

```math
L(I) = \\begin{cases}
1 & I_* = 0, \\\\
\\max(0, 1 - I/I_*) & I_* > 0.
\\end{cases}
```

``I`` is local `PAR` and ``I_*`` is `light_threshold` in the same units.
A positive threshold gives complete inhibition at and above that irradiance.
Setting the threshold to zero disables inhibition.
"""
@inline function linear_light_inhibition(PAR, light_threshold)
    iszero(light_threshold) && return one(PAR + light_threshold)
    ratio = PAR / light_threshold
    return max(zero(ratio), one(ratio) - ratio)
end

"""
    linear_light_saturation(PAR, light_threshold)

Return a linearly increasing light response capped at one.

```math
L(I) = \\min(1, I/I_*).
```

``I`` is nonnegative local `PAR` and ``I_* > 0`` is `light_threshold` in the same units.
"""
@inline function linear_light_saturation(PAR, light_threshold)
    ratio = PAR / light_threshold
    return min(one(ratio), ratio)
end

"""
    smith_light_limitation(PAR, alpha, maximum_rate)

Evaluate the dimensionless Smith light-response factor:

```math
L_{\\mathrm{S}}(I) =
\\frac{\\alpha I}{\\sqrt{\\mu_{\\max}^{2} + (\\alpha I)^{2}}}.
```

``I`` is `PAR`, ``\\alpha`` is the initial photosynthetic slope, and
``\\mu_{\\max}`` is `maximum_rate`, the growth-process rate scale.

The response is zero when ``\\alpha=0`` or ``\\mu_{\\max}=0``.

This modified rectangular-hyperbola response follows
[Smith (1936)](@cite Smith1936) and [Smith (1937)](@cite Smith1937).
"""
@inline function smith_light_limitation(PAR, alpha, maximum_rate)
    if alpha == zero(alpha) || maximum_rate == zero(maximum_rate)
        return zero(alpha)
    end
    light_rate = alpha * PAR
    return light_rate / sqrt(maximum_rate * maximum_rate + light_rate * light_rate)
end

"""
    exponential_light_limitation(PAR, light_scale)

Evaluate a saturating exponential light-response factor.

```math
L_I(I) = 1 - \\exp\\left(-\\frac{I}{K_I}\\right)
```

`PAR` is photosynthetically active radiation and `light_scale` is the positive
irradiance scale ``K_I``. This response is used in Eq. (A7) of
[Lévy, Klein & Tréguier (2001)](@cite Levy2001).

"""
@inline exponential_light_limitation(PAR, light_scale) =
    one(PAR + light_scale) - exp(-PAR / light_scale)

"""
    geider_light_response(PAR, alpha, maximum_rate, chlorophyll_to_carbon_ratio)

Evaluate the dimensionless Geider light-response factor:

```math
L_{\\mathrm{G}}(I) = 1 -
\\exp\\left(-\\frac{\\alpha^{\\mathrm{chl}}\\theta^{\\mathrm{C}}I}{\\mu_{\\max}}\\right).
```

``I`` is `PAR`, ``\\alpha^{\\mathrm{chl}}`` is `alpha` (the chlorophyll-specific
initial slope), ``\\theta^{\\mathrm{C}}`` is `chlorophyll_to_carbon_ratio`, and
``\\mu_{\\max}`` is `maximum_rate`. Multiplying this response by
`maximum_rate` gives the light-dependent growth scale.

The response is zero when ``\\mu_{\\max}=0``.

The light response follows the phytoplankton growth and acclimation model of
[Geider et al. (1997)](@cite Geider1997).
"""
@inline function geider_light_response(
    PAR, alpha, maximum_rate, chlorophyll_to_carbon_ratio
)
    maximum_rate == zero(maximum_rate) && return zero(maximum_rate)
    return one(maximum_rate) -
           exp((-alpha * chlorophyll_to_carbon_ratio * PAR) / maximum_rate)
end

"""
    geider_target_chlorophyll_ratio(absorbed_light, capacity, minimum_ratio, maximum_ratio)

Compute the target chlorophyll-to-carbon ratio for photoacclimation.

```math
\\theta_* = \\operatorname{clamp}\\left(
    \\frac{\\theta_{\\max}}{1 + \\theta_{\\max} A / (2 M)},
    \\theta_{\\min}, \\theta_{\\max}\\right)
```

`absorbed_light` is the chlorophyll-specific rate
``A = \\sum_\\lambda \\alpha_\\lambda I_\\lambda``.
`capacity` is the carbon-specific rate ``M`` before light limitation.
A nonpositive capacity gives the minimum ratio. At positive capacity,
darkness gives the maximum ratio.
"""
@inline function geider_target_chlorophyll_ratio(
    absorbed_light, capacity, minimum_ratio, maximum_ratio
)
    capacity > zero(capacity) || return minimum_ratio
    target =
        maximum_ratio /
        (one(maximum_ratio) + maximum_ratio * absorbed_light / (2 * capacity))
    return clamp(target, minimum_ratio, maximum_ratio)
end

"""
    geider_chlorophyll_synthesis(carbon, carbon_growth, specific_photosynthesis,
        absorbed_light; current_ratio, target_ratio, maximum_ratio, acclimation_rate)

Compute the signed chlorophyll tendency from synthesis and relaxation
using the Geider formulation in Darwin3.

```math
\\dot B = \\frac{\\theta_{\\max} P_C}{A \\theta_*} G
       + k (\\theta_* - \\theta) X
```

`carbon` is biomass ``X``, `carbon_growth` is its volumetric growth rate ``G``,
and `specific_photosynthesis` is the carbon-specific rate ``P_C`` evaluated
at the current chlorophyll-to-carbon ratio ``\\theta``. The synthesis coefficient
uses the target ratio ``\\theta_*`` from
[`geider_target_chlorophyll_ratio`](@ref Agate.Library.Light.geider_target_chlorophyll_ratio).
When absorbed light ``A`` or the target ratio is nonpositive, only relaxation at
rate ``k`` remains.
"""
@inline function geider_chlorophyll_synthesis(
    carbon,
    carbon_growth,
    specific_photosynthesis,
    absorbed_light;
    current_ratio,
    target_ratio,
    maximum_ratio,
    acclimation_rate,
)
    synthesis_ratio =
        if absorbed_light > zero(absorbed_light) && target_ratio > zero(target_ratio)
            maximum_ratio * specific_photosynthesis / (absorbed_light * target_ratio)
        else
            zero(maximum_ratio)
        end
    return synthesis_ratio * carbon_growth +
           acclimation_rate * (target_ratio - current_ratio) * carbon
end

end # module
