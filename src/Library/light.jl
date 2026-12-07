"""Photosynthetically Active Radiation (PAR) utilities."""

module Light

using Oceananigans.Units

const year = years = 365day

export CyclicalPAR, cyclical_par_at_depth

"""
    cyclical_par_at_depth(z, t)

Evaluate idealized seasonal photosynthetically active radiation (PAR) at time
``t`` and depth ``z``:

```math
\\begin{aligned}
I(z,t) &= I_0(t)\\exp(kz), \\\\
I_0(t) &= \\frac{60\\,c(t)}{1+0.2\\exp[-u(t)^2]} + 2, \\\\
c(t) &= 1-\\cos\\left(\\frac{2\\pi(t+15\\,\\mathrm{d})}{Y}\\right), \\\\
u(t) &= \\frac{\\operatorname{mod}(t,Y)-200\\,\\mathrm{d}}{50\\,\\mathrm{d}}.
\\end{aligned}
```

Here ``Y=365\\,\\mathrm{d}``, ``\\mathrm{d}`` denotes one day, and
``k=0.2\\,\\mathrm{m}^{-1}`` for depth ``z`` in metres. In Oceananigans,
``z<0`` below the surface, so light attenuates with depth.
"""
@inline function cyclical_par_at_depth(z, t)
    PAR⁰ =
        60 *
        (1 - cos((t + 15days) * 2π / year)) *
        (1 / (1 + 0.2 * exp(-((mod(t, year) - 200days) / 50days)^2))) + 2
    return PAR⁰ * exp(0.2 * z)
end

"""
    CyclicalPAR(z)

Return a callable PAR forcing function at fixed depth `z`.

`CyclicalPAR(z)(t)` evaluates the same seasonal, depth-attenuated light
field as `cyclical_par_at_depth(z, t)`. The full equation is provided by
[`cyclical_par_at_depth`](@ref Agate.Library.Light.cyclical_par_at_depth) in the
Scientific formulation library. For gridded models, the latter function can
be supplied to `Oceananigans.Fields.FunctionField`.
"""
struct CyclicalPAR{Z}
    z::Z
end

@inline (p::CyclicalPAR)(t) = cyclical_par_at_depth(p.z, t)

end # module
