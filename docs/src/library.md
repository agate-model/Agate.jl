# Scientific formulation library

Agate provides reusable numerical formulations for biological processes and
factors. The scientific publications cited below describe the corresponding
formulations or their foundations. See [Defining models](@ref defining_models_guide)
for examples of using them in a model.

## Allometry

```@autodocs
Modules=[Agate.Library.Allometry]
Private = false
```

## Light

Agate provides reusable light forcing utilities. Gridded PAR fields and
their Oceananigans integration are provided by OceanBioME's
`PrescribedPhotosyntheticallyActiveRadiation`.

```@autodocs
Modules=[Agate.Library.Light]
Private = false
```

## Mortality

```@autodocs
Modules=[Agate.Library.Mortality]
Private = false
```

## Nutrients

The `Monod` formulation describes saturating nutrient limitation
[Monod1949](@cite). The `NormalizedDroop` formulation rescales a
cellular-quota response based on Droop's growth model [Droop1973](@cite).
`Parker1993` represents ammonium inhibition of nitrate uptake
[Parker1993](@cite).

`Liebig` takes the minimum of several limitation factors. The historical
origins of this minimum principle are reviewed by van der Ploeg and
colleagues [VanDerPloeg1999](@cite). `FrankTNorm` provides a smooth
combination based on the Frank t-norm [Frank1979](@cite).

```@autodocs
Modules=[Agate.Library.Nutrients]
Private = false
```

## Photosynthesis

The `Smith` light response is associated with Smith's work on saturating
photosynthesis–irradiance relationships [Smith1936](@cite)
[Smith1937](@cite). `Geider` incorporates chlorophyll-to-carbon information
into the light response [Geider1997](@cite). The saturating exponential
light response is also used in ocean biogeochemical models
[Levy2001](@cite).

```@autodocs
Modules=[Agate.Library.Photosynthesis]
Private = false
```

## Predation

The Holling type-II response describes saturating consumption
[Holling1959](@cite). The scientific assumptions involved in grazing on
multiple prey types and prey switching are discussed by
[Gentleman2003](@cite).

```@autodocs
Modules=[Agate.Library.Predation]
Private = false
```

## Remineralization

```@autodocs
Modules=[Agate.Library.Remineralization]
Private = false
```

## Temperature

```@autodocs
Modules=[Agate.Library.Temperature]
Private = false
```
