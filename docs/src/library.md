# Scientific formulation library

Agate provides mathematical responses for growth, nutrient limitation, consumption,
mortality and related processes. The entries below describe the equations and their
parameters. See [Defining models](@ref defining_models_guide) for examples of
using these formulations in a scientific model.

## Light responses

```@docs
Agate.Library.Photosynthesis.smith_light_limitation
Agate.Library.Photosynthesis.exponential_light_limitation
Agate.Library.Photosynthesis.geider_light_response
Agate.Library.Photosynthesis.geider_target_chlorophyll_ratio
Agate.Library.Photosynthesis.geider_chlorophyll_synthesis
```

The [custom light-response tutorial](@ref custom_photoinhibition_example)
implements photoinhibition and compares growth under different irradiances.

## Nutrient responses

```@docs
Agate.Library.Nutrients.monod_limitation
Agate.Library.Nutrients.inhibited_monod_limitation
Agate.Library.Nutrients.inhibited_nitrogen_weights
Agate.Library.Nutrients.parker1993_limitation
Agate.Library.Nutrients.normalized_droop_limitation
Agate.Library.Nutrients.quota_uptake_regulation
```

## Combining limitation factors

```@docs
Agate.Library.Nutrients.liebig_minimum
Agate.Library.Nutrients.frank_tnorm
```

## Temperature

```@docs
Agate.Library.Temperature.q10_temperature_factor
```

The [custom temperature-response tutorial](@ref custom_temperature_response_example)
implements a peaked thermal response with ordered physiological limits.

## Grazing and consumption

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
