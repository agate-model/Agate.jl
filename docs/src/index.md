# Agate.jl

Agate.jl is a Julia package for modelling aquatic ecosystems.

Agate supports **trait-based, size-structured models**,
an approach in plankton ecology used by models such as Darwin
[FollowsDutkiewicz2011, Ward2012, Dutkiewicz2020](@cite). Users can configure
one or many plankton types, each with one or more size classes, and specify
how traits such as cell size affect growth and feeding
[LitchmanKlausmeier2008](@cite).

You can start with an existing model and adjust it to explore different
scientific questions, or build your own model using reusable building blocks.
Agate models can be run on their own or as part of larger ocean simulations.

## Using models

Start with the [Quick start](@ref) to run a model and see the results. Further
examples show [Onyx in a SciML box model](@ref sciml_box_model_example) and
[FrankenLOBSTER in an OceanBioME box model](@ref frankenlobster_example).
Once you have run a simulation, you can
[change plankton sizes, parameters and interactions](@ref configuring_models_guide).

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
