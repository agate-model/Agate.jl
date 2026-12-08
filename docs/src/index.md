# Agate.jl

Agate.jl is a Julia package for modelling aquatic ecosystems, such as how
plankton grow, consume nutrients, and interact with one another.

Agate supports **trait-based, size-structured models**: properties such as
plankton cell size can influence growth and feeding [LitchmanKlausmeier2008](@cite).
Models can represent one or many plankton types, each with a configurable number
of size classes, enabling studies of communities with different physiological
and ecological traits [FollowsDutkiewicz2011, Dutkiewicz2020](@cite).

You can start with an existing model and adjust it to explore different
scientific questions, or build your own model using reusable building blocks.
Agate models can be run on their own or as part of larger ocean simulations.

## Using models

Start with the [Quick start](@ref) to run a model and see the results. You can
choose a model from [Onyx.jl](@ref Onyx) or [FrankenLOBSTER.jl](@ref FrankenLOBSTER),
then [change plankton sizes, parameters and interactions](@ref configuring_models_guide).
The [standalone box-model example](@ref sciml_box_model_example) shows another
way to run a simulation.

## Defining models

If you want to create your own ecosystem model,
[Defining models](@ref defining_models_guide) introduces the scientific building
blocks. You can start with the examples of
[mixotrophy](@ref mixotrophy) or
[bacteria consuming organic matter](@ref detritus_bacteria).

## Developing Agate

The [contributor guide](contributing.md) covers development setup, tests, and
contributions to Agate.jl. The [architecture overview](architecture_overview.md)
explains how Agate works internally. The
[scientific formulation library](library.md) and [API reference](api.md) provide
additional details.
