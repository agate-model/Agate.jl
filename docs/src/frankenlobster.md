# [FrankenLOBSTER.jl](@id FrankenLOBSTER)

[FrankenLOBSTER.jl](https://github.com/agate-model/FrankenLOBSTER.jl) combines
plankton modelled by Agate.jl with nutrient and detritus cycling from
OceanBioME's [`LOBSTER`](https://oceanbiome.github.io/OceanBioME.jl/stable/model_components/biogeochemical/LOBSTER/).
You can change plankton groups, their sizes, and model parameters to explore
different ecosystems.

## Get started

FrankenLOBSTER defines the living plankton community. Pass that component to
`LOBSTER` to connect it to OceanBioME's nutrient and detritus model. The
following constructs the ecosystem for a single well-mixed water parcel:

```@example frankenlobster_model
using Agate, FrankenLOBSTER, OceanBioME, Oceananigans
using OceanBioME.Models.NutrientsPlanktonDetritusModels: LOBSTER
using Oceananigans.Fields: ConstantField
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers

grid = BoxModelGrid();
plankton = FrankenLOBSTER.construct_plankton(; grid);
light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100.0));
bgc = LOBSTER(grid; plankton, light_attenuation);

required_biogeochemical_tracers(plankton)
```

The returned tracers are the living phytoplankton, zooplankton and bacteria.
The [one-year box-model example](@ref frankenlobster_example) shows how to
initialize and run the coupled model.

## Change the model

For example, change the maximum growth rate of one phytoplankton size class:

```julia
plankton = FrankenLOBSTER.construct_plankton(;
    grid, parameters=(maximum_growth_rate=(P_1=1e-5,),)
)
```

Use `size_structure` to select plankton groups and sizes. See
[Configuring existing models](@ref configuring_models_guide) for more examples.

## [How the coupling works](@id frankenlobster_coupling_reference)

Agate calculates biological processes involving the living plankton. OceanBioME
updates the nutrient and detritus tracers they share. The coupled model
therefore includes more tracers than the plankton component alone:

```@example frankenlobster_model
required_biogeochemical_tracers(bgc.underlying_biogeochemistry)
```

The additional tracers include `NO₃`, `NH₄`, `DOM`, `sPOM`, `bPOM` and
temperature (`T`). The principal exchanges are:

| Biological process               | Effect on OceanBioME's tracers                          |
|:-------------------------------- |:------------------------------------------------------- |
| Phytoplankton growth             | Uptake of `NO₃` or `NH₄`                                |
| Bacterial growth                 | Consumption of `DOM`                                    |
| Exudation, grazing and mortality | Production of dissolved, particulate or inorganic waste |

The nutrient component must provide `NO₃` and `NH₄`, and the detritus component
must provide `DOM` for bacterial consumption. The coupling checks these
requirements. For details about choosing the nutrient and detritus components,
see [OceanBioME's NPD framework](https://oceanbiome.github.io/OceanBioME.jl/stable/model_components/biogeochemical/abstract_NPD_models/).

### OceanBioME's waste-flux interface

OceanBioME defines three methods for receiving material released by plankton:

| OceanBioME method | Material returned          |
|:----------------- |:-------------------------- |
| `solid_waste`     | Particulate organic matter |
| `dissolved_waste` | Dissolved organic matter   |
| `inorganic_waste` | Inorganic nutrients        |

Agate calculates these fluxes, and its `NPDPlankton` adapter supplies them to
the corresponding OceanBioME methods. The internal Agate pools named
`:solid_waste`, `:dissolved_waste` and `:inorganic_waste` collect the calculated
fluxes; **they are not additional OceanBioME tracers**. FrankenLOBSTER connects
them through `exchange_tracers` automatically. When evaluating these
fluxes, the internal waste-pool inputs are treated as zero because they are
flux destinations, not concentrations. See the [Agate API reference](api.md)
for the adapter interface.

## Conversion settings

The plankton model supplies conversion ratios used by OceanBioME. You can, for
example, change the chlorophyll-to-nitrogen ratio when constructing it:

```@example frankenlobster_model
configured_plankton = FrankenLOBSTER.construct_plankton(;
    grid, settings=(chlorophyll_ratio=1.5,)
);
Agate.Introspection.model_settings(configured_plankton)
```

The default chlorophyll-to-nitrogen ratio is `1.31` mg chlorophyll per mmol N,
while the carbon-to-nitrogen ratio defaults to `6.56` mmol C per mmol N.
OceanBioME uses these settings for chlorophyll and elemental conversions.
The constant light field above does not depend on chlorophyll; light models
with chlorophyll-dependent attenuation can use the calculated chlorophyll.
Agate runtimes wrapped directly in `NPDPlankton` must also supply both
conversion settings.

## Temperature and light

Temperature (`T`) is supplied as a tracer in the coupled model.
Photosynthetically active radiation (`PAR`) comes from the chosen
light-attenuation model. For example, with `bgc` from above:

```julia
model = BoxModel(; biogeochemistry=bgc)
set!(model; NO₃=7.0, NH₄=0.1, DOM=0.1, P_1=0.01, H_1=0.01, T=20.0)
```

The [FrankenLOBSTER in an OceanBioME box model](@ref frankenlobster_example)
example initializes all tracers, records daily output for one year, and plots
the nutrient, detritus and plankton concentrations.

### When does simulation time matter?

OceanBioME passes current tracer concentrations and environmental conditions
to Agate, which uses them to evaluate biological rates. A changing light field
can therefore change growth even when the rate equation does not refer to time
explicitly. For example, Agate's `CyclicalPAR` utility provides different
light values at the same depth at different times:

```@example frankenlobster_model
using Agate.Library.Light: CyclicalPAR
using Oceananigans.Units: day

light = CyclicalPAR(-5.0) # 5 m below the surface
(PAR_day_0=light(0.0), PAR_day_180=light(180day))
```

Agate's compiled equations also accept a simulation-time argument, `t` (in
seconds). OceanBioME passes the current time for living-plankton tendencies;
its nutrient, detritus and waste-flux hooks currently evaluate Agate with
`t=0`. That yields the same rates for FrankenLOBSTER because its biological
formulations depend on the supplied state and environment, not on `t` itself.

A rate with an explicit seasonal dependence would behave differently:

```@example frankenlobster_model
seasonal_factor(t) = 1 + 0.2sin(2π * t / (365day))
(seasonal_factor(0.0), seasonal_factor(365day / 4))
```

A biological formulation with this explicit dependence on `t` would also
require the current simulation time when evaluating nutrient uptake and waste
production.

## Save a configuration

A model recipe records the formulation, sizes, parameters and settings so the
same configuration can be reconstructed:

```julia
_, recipe = FrankenLOBSTER.construct_plankton_plus_recipe(; grid)
Agate.Construction.export_recipe("frankenlobster.json", recipe)
replayed = FrankenLOBSTER.construct_plankton(
    Agate.Construction.import_recipe("frankenlobster.json"); grid
)
```

See the [runnable recipe example](@ref export_model_recipe) for the full
workflow.

## Constructor API

Use `construct_plankton` when supplying only the living community to OceanBioME.
To supply both plankton and detritus, use `construct`. For the box model,
reuse the prescribed light field from the first example.

```@example frankenlobster_model
components = FrankenLOBSTER.construct(; grid);
coupled_bgc = LOBSTER(grid; components..., light_attenuation);
keys(components)
```

```@docs
FrankenLOBSTER.construct_plankton
FrankenLOBSTER.construct_plankton_plus_recipe
FrankenLOBSTER.construct
FrankenLOBSTER.construct_plus_recipe
```
