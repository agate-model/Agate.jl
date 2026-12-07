# [Onyx.jl](@id Onyx)

[Onyx.jl](https://github.com/agate-model/Onyx.jl) is an ecosystem-model provider
built with Agate.jl. Its constructor returns a ready-to-use plankton model for
SciML or OceanBioME simulations.

## Default community

Onyx uses two phytoplankton SizeClasses (`2` and `10` μm) and two zooplankton SizeClasses
(`20` and `100` μm) by default. The default predator:prey diameter ratio is `10`, and living-prey
grazing uses `PreferentialGrazing(switching_exponent=1)`, so each consumer shares one maximum
ingestion capacity across its prey community.

## Get started

```julia
using Onyx
bgc = Onyx.construct()
```

The [Quick start](@ref) runs the default model with OceanBioME, and the
[SciML box-model example](@ref sciml_box_model_example) runs it as an ODE.
[Configuring existing models](@ref configuring_models_guide) introduces
constructor-level parameter and PFT changes; the
[Size structure example](@ref size_structure_example) and
[Predator-prey palatability example](@ref predator_prey_palatability_example)
show complete experiments. To preserve construction choices, follow the
[recipe example](@ref export_model_recipe).

## Constructor API

```@docs
Onyx.construct
Onyx.construct_plus_recipe
```
