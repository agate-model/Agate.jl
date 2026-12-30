# Scientific formulation library

Agate provides mathematical responses for growth, nutrient limitation, consumption,
mortality and related processes. The entries below describe the equations and their
parameters. See [Defining models](@ref defining_models_guide) for examples of
using these formulations in a scientific model.

## Light responses

```@docs
Agate.Library.Light.linear_light_inhibition
Agate.Library.Light.linear_light_saturation
Agate.Library.Light.smith_light_limitation
Agate.Library.Light.exponential_light_limitation
Agate.Library.Light.geider_light_response
Agate.Library.Light.geider_target_chlorophyll_ratio
Agate.Library.Light.geider_chlorophyll_synthesis
```

The [custom light-response tutorial](@ref custom_photoinhibition_example)
implements photoinhibition and compares growth under different irradiances.

## Nutrient responses

```@docs
Agate.Library.Nutrients.linear_uptake
Agate.Library.Nutrients.monod_limitation
Agate.Library.Nutrients.wroblewski1977_limitation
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
Agate.Library.Temperature.exponential_temperature_factor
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

See [`Agate.Processes.Mortality`](@ref) for linear and quadratic losses across inventories.

```@docs
Agate.Library.Mortality.linear_loss
Agate.Library.Remineralization.linear_remineralization
```

## Metal binding and scavenging

```@docs
Agate.Library.Chemistry.free_metal_concentration
Agate.Library.Chemistry.particle_scavenging
```

## Allometry and size-dependent interactions

```@docs
Agate.Library.Allometry.PowerLaw
Agate.Library.Allometry.SplitPowerLaw
Agate.Library.Allometry.allometric_palatability_unimodal
Agate.Library.Allometry.allometric_palatability_log_gaussian
```
