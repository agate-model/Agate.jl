# [FrankenLOBSTER coupling with OceanBioME](@id frankenlobster_coupling_reference)

FrankenLOBSTER uses **Agate** to model living plankton and OceanBioME's
[`LOBSTER`](https://oceanbiome.github.io/OceanBioME.jl/stable/model_components/biogeochemical/LOBSTER/)
to model nutrients and detritus. Agate calculates plankton processes; OceanBioME
updates the shared nutrient and detritus tracers.

For a complete simulation, see the [FrankenLOBSTER example](@ref frankenlobster_example).

## Construct the coupled model

Create the plankton component, pass it to `LOBSTER`, and inspect the tracers:

```@example frankenlobster_coupling
using Agate, FrankenLOBSTER, OceanBioME, Oceananigans
using OceanBioME.Models.NutrientsPlanktonDetritusModels: LOBSTER
using Oceananigans.Fields: ConstantField
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers

grid = RectilinearGrid(CPU(); size=(1, 1, 4), extent=(1, 1, 40));
plankton = FrankenLOBSTER.construct(; grid, settings=(chlorophyll_ratio=1.5,));
light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100.0));
bgc = LOBSTER(grid; plankton, light_attenuation);

required_biogeochemical_tracers(plankton)
```

The coupled model also includes the tracers supplied by OceanBioME:

```@example frankenlobster_coupling
required_biogeochemical_tracers(bgc.underlying_biogeochemistry)
```

The first tuple contains Agate's living plankton (`P_1`, `P_2`, `Z_1`, `Z_2`,
`H_1` by default). The second contains the complete model's tracers, including
OceanBioME's `NO₃`, `NH₄`, `DOM`, `sPOM`, `bPOM` and the temperature tracer `T`.

## Nutrient and detritus coupling

The components interact through the same tracers:

| Agate process                             | Effect in the OceanBioME model                                                                 |
|:----------------------------------------- |:---------------------------------------------------------------------------------------------- |
| Phytoplankton growth                      | Consumes `NO₃` or `NH₄`                                                                        |
| Bacterial growth                          | Consumes `DOM`                                                                                 |
| Plankton exudation, grazing and mortality | Returns dissolved, particulate or inorganic material through OceanBioME's waste-flux interface |

FrankenLOBSTER requires the OceanBioME nutrient component to provide `NO₃` and
`NH₄`, and its detritus component to provide `DOM` for bacterial consumption.
These requirements are checked when the components are coupled.

The choice and configuration of detritus components belong to
[OceanBioME's NPD framework](https://oceanbiome.github.io/OceanBioME.jl/stable/model_components/biogeochemical/abstract_NPD_models/).

## OceanBioME's waste-flux interface

OceanBioME defines the `solid_waste`, `dissolved_waste` and `inorganic_waste`
plankton-interface methods. Agate's `NPDPlankton` adapter evaluates
FrankenLOBSTER's biological equations and supplies the corresponding fluxes to
these **OceanBioME methods**:

| OceanBioME method | Material returned to the coupled model |
|:----------------- |:-------------------------------------- |
| `solid_waste`     | Particulate organic matter             |
| `dissolved_waste` | Dissolved organic matter               |
| `inorganic_waste` | Inorganic nutrients                    |

FrankenLOBSTER's internal `:solid_waste`, `:dissolved_waste` and
`:inorganic_waste` pools accumulate the rates passed to those methods. Their
names reflect OceanBioME's interface; **they are not additional tracers** in
the OceanBioME simulation. The adapter connects the pools to the methods
through `exchange_tracers`, which FrankenLOBSTER configures automatically.
See the [OceanBioME NPD interface](https://oceanbiome.github.io/OceanBioME.jl/stable/model_implementation/)
and the [Agate API reference](api.md) for the low-level contract.

## Conversion settings

The `settings` keyword in the construction example changes the chlorophyll-to-nitrogen
ratio from its default of `1.31` to `1.5` (mg chlorophyll per mmol N). The
carbon-to-nitrogen ratio retains its default of `6.56` (mmol C per mmol N).
Inspect the effective values passed from Agate to OceanBioME:

```@example frankenlobster_coupling
Agate.Introspection.model_settings(plankton)
```

OceanBioME uses the carbon ratio for elemental conversion and the chlorophyll
ratio to calculate chlorophyll from Agate's phytoplankton tracers. The prescribed
constant `PAR` in this example does not depend on chlorophyll; a light model
with chlorophyll-dependent attenuation can use the calculated chlorophyll.

Standalone Agate runtimes wrapped directly in `NPDPlankton` also supply these
settings.

## Temperature and light

Temperature (`T`) is read from the Oceananigans model's tracer fields.
Photosynthetically active radiation (`PAR`) comes from the light-attenuation
model. With `bgc` from above, for example:

```julia
model = NonhydrostaticModel(grid; biogeochemistry=bgc)
set!(model; NO₃=7.0, NH₄=0.1, DOM=0.1, P_1=0.01, H_1=0.01, T=20.0)
```

The [complete simulation example](@ref frankenlobster_example) initializes all
default tracers.

## Saving a configuration

Export and reconstruct a model recipe to reuse the same formulation, sizes,
parameters and settings:

```julia
_, recipe = FrankenLOBSTER.construct_plus_recipe(; grid)
Agate.Construction.export_recipe("frankenlobster.json", recipe)
replayed = FrankenLOBSTER.construct(
    Agate.Construction.import_recipe("frankenlobster.json"); grid
)
```

See the [runnable recipe example](@ref export_model_recipe) for the complete
workflow.
