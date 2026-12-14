# [Configuring existing models](@id configuring_models_guide)

You can start with an existing model and change its parameters, plankton sizes,
or interactions. The examples below use [Onyx](@ref Onyx), a model of plankton,
nutrients and detritus.

## Start with the default model

```julia
using Agate: Onyx
bgc = Onyx.construct()
```

This creates a model using Onyx's defaults. The [Quick start](quick_start.md)
shows how to run it in a simulation.

## Change a parameter

For example, change the preferred predator-to-prey size ratio for one
zooplankton class (`Z_1`):

```julia
bgc = Onyx.construct(; parameters=(optimum_predator_prey_ratio=(Z_1=5.0,),))
```

Other parameters keep their default values.

## Change plankton sizes

For example, use one zooplankton size class with a diameter of 20 micrometres:

```julia
bgc = Onyx.construct(; size_structure=(zooplankton=(Z=[20.0],),))
```

Here, `Z` is the zooplankton type, and the phytoplankton keep their default
sizes. The [Size structure example](@ref size_structure_example) shows more
options, including different plankton types.

## More ways to configure a model

You can also change [predator-prey interactions](@ref predator_prey_palatability_example),
explore [size-dependent parameters](@ref allometric_relationships_example),
and [save and replay a configuration](@ref export_model_recipe).

[FrankenLOBSTER.jl](@ref FrankenLOBSTER) is another model package. It combines
Agate's plankton with OceanBioME's
[`LOBSTER`](https://oceanbiome.github.io/OceanBioME.jl/stable/model_components/biogeochemical/LOBSTER/)
model. The [seasonal bloom example](@ref npd_plankton_example) shows how
the same coupling works for a single phytoplankton population.
