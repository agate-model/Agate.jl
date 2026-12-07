# [Onyx.jl](@id Onyx)

[Onyx.jl](https://github.com/agate-model/Onyx.jl) is a ready-to-use model of
plankton, nutrients and detritus built with Agate.jl. You can run it as a simple
box model or include it in an ocean simulation.

## Get started

```julia
using Onyx
bgc = Onyx.construct()
```

The [Quick start](@ref) runs this model with OceanBioME, while the
[SciML box-model example](@ref sciml_box_model_example) runs the same scientific
model as an ODE.

## What's in the default model?

Onyx includes two phytoplankton size classes (`P_1` and `P_2`, 2 and 10 μm),
two zooplankton classes (`Z_1` and `Z_2`, 20 and 100 μm), and a nutrient (`N`)
and detritus (`D`) pool. The preferred predator-to-prey diameter ratio is 10.
Living-prey consumption uses a shared maximum ingestion capacity per consumer,
with `PreferentialGrazing(switching_exponent=1)`.

## What can be configured?

  - `parameters`: biological rates, allometric relationships and interaction matrices.
    See [Predator-prey palatability](@ref predator_prey_palatability_example) and
    [Allometric parameters](@ref allometric_relationships_example).
  - `size_structure`: role-scoped PFT names and diameters. See
    [Size structure](@ref size_structure_example) and
    [Named PFTs](@ref named_pfts_example).
  - `sinking_tracers` and `open_bottom`: sinking configuration.
  - `grid`, `arch` and `scalar_type`: runtime grid, architecture and numeric precision.

[Configuring existing models](@ref configuring_models_guide) explains the
constructor workflow, inspection of realized tracers and
[saving and replaying a recipe](@ref export_model_recipe).

## Constructor API

```@docs
Onyx.construct
Onyx.construct_plus_recipe
```
