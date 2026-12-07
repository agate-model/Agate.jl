# Scientific formulation library

Agate provides mathematical responses for growth, nutrient limitation, consumption,
mortality and related processes. The entries below describe the equations and their
parameters. See [Defining models](@ref defining_models_guide) for examples of
using these formulations in a scientific model.

## Light responses

The Smith photosynthesis response is based on [Smith1936](@cite) and
[Smith1937](@cite), the Geider response on [Geider1997](@cite), and the
exponential light response is also used in ocean biogeochemical models
[Levy2001](@cite).

```@docs
Agate.Library.Photosynthesis.smith_light_limitation
Agate.Library.Photosynthesis.exponential_light_limitation
Agate.Library.Photosynthesis.geider_light_response
```

## Nutrient responses

Monod limitation [Monod1949](@cite), Droop quota limitation [Droop1973](@cite)
and ammonium inhibition of nitrate uptake [Parker1993](@cite) are represented
alongside alternative nutrient-limitation and uptake responses.

```@docs
Agate.Library.Nutrients.monod_limitation
Agate.Library.Nutrients.inhibited_monod_limitation
Agate.Library.Nutrients.parker1993_limitation
Agate.Library.Nutrients.normalized_droop_limitation
Agate.Library.Nutrients.quota_uptake_regulation
```

## Combining limitation factors

Liebig's minimum principle is discussed by [VanDerPloeg1999](@cite). The
Frank t-norm provides a smooth alternative [Frank1979](@cite).

```@docs
Agate.Library.Nutrients.liebig_minimum
Agate.Library.Nutrients.frank_tnorm
```

## Temperature

```@docs
Agate.Library.Temperature.q10_temperature_factor
```

## Grazing and consumption

The Holling type-II response describes saturating consumption
[Holling1959](@cite). Multi-prey allocation and switching are discussed by
[Gentleman2003](@cite).

```@docs
Agate.Library.Predation.holling_type_ii
Agate.Library.Predation.linear_predation_loss
Agate.Library.Predation.proportional_predation_loss
Agate.Library.Predation.switching_predation_loss
Agate.Processes.HeterotrophicConsumption
```

## Mortality and remineralization

```@docs
Agate.Library.Mortality.linear_loss
Agate.Processes.QuadraticMortality
Agate.Library.Remineralization.linear_remineralization
```

## Allometry and size-dependent interactions

```@docs
Agate.Library.Allometry.PowerLaw
Agate.Library.Allometry.SplitPowerLaw
Agate.Library.Allometry.allometric_palatability_unimodal_protection
```

## Light forcing

The functions below provide an idealized time-varying PAR field, including
attenuation with depth. In gridded Oceananigans simulations, light fields can
also be supplied through OceanBioME.

```@docs
Agate.Library.Light.cyclical_par_at_depth
```
