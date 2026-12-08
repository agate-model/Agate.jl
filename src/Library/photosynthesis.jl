"""Light-response kernels used by phytoplankton growth formulations."""
module Photosynthesis

export smith_light_limitation, geider_light_response, exponential_light_limitation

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

end # module
