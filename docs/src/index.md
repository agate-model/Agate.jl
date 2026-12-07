# Agate.jl

Agate.jl provides reusable scientific components and a way to assemble them into
composable aquatic ecosystem models. You can **run an existing ecosystem model**
from a separate model package, or **define a new model** by combining components,
processes, and parameters. Models can be simulated with SciML or through
[OceanBioME.jl](https://oceanbiome.github.io/OceanBioME.jl/stable/) and
[Oceananigans.jl](https://clima.github.io/OceananigansDocumentation/stable/).

## Using models

Start with a ready-to-use model from [Onyx.jl](@ref Onyx) or
[FrankenLOBSTER.jl](@ref FrankenLOBSTER). The [Quick start](@ref) runs Onyx in a
well-mixed OceanBioME simulation; the [SciML box-model example](@ref sciml_box_model_example)
shows a standalone ODE alternative. Once a model runs, see
[Configuring existing models](@ref configuring_models_guide) to change parameters,
plankton sizes, and scientific choices exposed by its constructor.

## Defining models

[Defining models](@ref defining_models_guide) introduces Agate's public scientific
building blocks. Start from runnable examples of
[mixotrophy](@ref mixotrophy) or
[bacterioplankton and material consumption](@ref detritus_bacteria).

## Developing Agate

The [contributor guide](contributing.md) covers development setup, tests, and
contributions to Agate.jl itself. The
[architecture overview](architecture_overview.md) describes the compiler and
runtime internals. The [scientific formulation library](library.md) and
[API reference](api.md) are shared references for all three paths.
