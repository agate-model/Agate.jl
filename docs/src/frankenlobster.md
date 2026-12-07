# [FrankenLOBSTER.jl](@id FrankenLOBSTER)

[FrankenLOBSTER.jl](https://github.com/agate-model/FrankenLOBSTER.jl) combines
plankton modelled by Agate.jl with nutrient and detritus cycling from
OceanBioME's [`LOBSTER`](https://oceanbiome.github.io/OceanBioME.jl/stable/model_components/biogeochemical/LOBSTER/). You can change plankton groups, their sizes, and model
parameters to explore different ecosystems.

## Get started

The default community includes phytoplankton, zooplankton and bacteria. To
create its plankton component:

```julia
using FrankenLOBSTER
using Oceananigans

grid = RectilinearGrid(CPU(); size=(1, 1, 4), extent=(1, 1, 40))
plankton = FrankenLOBSTER.construct(; grid)
```

To run the model, combine this component with `LOBSTER`. The
[complete FrankenLOBSTER example](@ref frankenlobster_example) shows how to set
up the simulation, including nutrients, light and initial conditions.

## Change the model

For example, you can change the growth rate of one phytoplankton size class:

```julia
plankton = FrankenLOBSTER.construct(; grid, parameters=(maximum_growth_rate=(P_1=1e-5,),))
```

You can also choose different plankton groups and sizes with `size_structure`.
See [Configuring existing models](@ref configuring_models_guide) for these
constructor options and more examples.

## Save a model configuration

`construct_plus_recipe` lets you save the choices used to build a model and
replay them later. The
[runnable recipe example](@ref export_model_recipe) introduces this workflow.

## Advanced: coupling and tracer ownership

For the detailed requirements of combining Agate with OceanBioME's `LOBSTER`,
including native tracers, exchange channels, model settings and numerical
coupling, see the
[FrankenLOBSTER coupling reference](@ref frankenlobster_coupling_reference).

## Constructor API

```@docs
FrankenLOBSTER.construct
FrankenLOBSTER.construct_plus_recipe
```
