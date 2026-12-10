# Independent three-tracer NPZ evaluator. This is an original implementation
# of the biological equations in Spitz, Newberger & Allen (2003), Appendix A.1,
# based on Franks, Wroblewski & Flierl (1986); no OceanBioME/Agate code is used.
# https://doi.org/10.1029/2001JC001181
# https://doi.org/10.1007/BF00397577
# Units: tracers in mmol N m^-3; rates in s^-1; PAR is prescribed.

using Oceananigans.Units: day

const FRANKS_NPZ_PARAMETERS = (
    maximum_growth_rate=1.5 / day,
    light_slope=0.025 / day,
    nutrient_half_saturation=1.0,
    maximum_grazing_rate=0.52 / day,
    ivlev_coefficient=0.06,
    phytoplankton_mortality=0.1 / day,
    zooplankton_mortality=0.145 / day,
    assimilation=0.7,
)

struct FranksNPZ{T}
    maximum_growth_rate::T
    light_slope::T
    nutrient_half_saturation::T
    maximum_grazing_rate::T
    ivlev_coefficient::T
    phytoplankton_mortality::T
    zooplankton_mortality::T
    assimilation::T
end
FranksNPZ(p::NamedTuple) = FranksNPZ(values(p)...)

@inline function franks_growth(model::FranksNPZ, N, P, PAR)
    light_rate = model.light_slope * PAR
    light_limited =
        model.maximum_growth_rate * light_rate /
        sqrt(model.maximum_growth_rate^2 + light_rate^2)
    return light_limited * N / (model.nutrient_half_saturation + N) * P
end

@inline franks_grazing(model::FranksNPZ, P, Z) =
    model.maximum_grazing_rate * Z * (1 - exp(-model.ivlev_coefficient * P))

# OceanBioME-style callable tracer tendencies, implemented directly from equations.
@inline function (m::FranksNPZ)(::Val{:N}, x, y, z, t, N, P, Z, PAR)
    return -franks_growth(m, N, P, PAR) +
           m.phytoplankton_mortality * P +
           m.zooplankton_mortality * Z +
           (1 - m.assimilation) * franks_grazing(m, P, Z)
end
@inline function (m::FranksNPZ)(::Val{:P}, x, y, z, t, N, P, Z, PAR)
    return franks_growth(m, N, P, PAR) - franks_grazing(m, P, Z) -
           m.phytoplankton_mortality * P
end
@inline function (m::FranksNPZ)(::Val{:Z}, x, y, z, t, N, P, Z, PAR)
    return m.assimilation * franks_grazing(m, P, Z) - m.zooplankton_mortality * Z
end
