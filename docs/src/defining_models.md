# [Defining models](@id defining_models_guide)

Agate's scientific authoring interface lets you define a new ecosystem model
from named components, processes, and parameters. Model definition is a separate
workflow from configuring an existing provider such as
[Onyx.jl](@ref Onyx): start with [Using models](@ref configuring_models_guide)
when the model you need already has a constructor.

## The scientific building blocks

  - **Components** describe living plankton (`Plankton`) and material pools
    (`Pool`), including their modeled states and, where applicable, size classes.
  - **Processes** such as `Growth` and `Consumption` declare biological
    interactions among those components. Environmental factors and scientific
    formulations describe what modifies their rates.
  - **Parameters** hold named scientific quantities, which processes reference
    through explicit bindings.
  - **`ModelDefinition`** brings the components, processes, and parameters together;
    `Agate.Construction.construct` turns the definition into a model that can
    be inspected and simulated.

This is the public scientific interface. Internal validation, lowering, and
runtime data structures are described separately in the
[architecture overview](architecture_overview.md).

## Start from a runnable scientific definition

The [mixotrophy example](@ref mixotrophy) shows a plankton component that both
grows and consumes prey. Its central construction step is:

```julia
# After defining components, processes, and parameters as in the example:
definition = ModelDefinition(; components, processes, parameters)
bgc = construct(definition)
```

The [bacterioplankton example](@ref detritus_bacteria) demonstrates consumption
of a nonliving POM pool and grazing of living bacteria. Both examples provide
the complete imports, scientific declarations, parameters, construction, and
introspection needed to run them independently.

## Continue from a scientific definition

The [scientific formulation library](library.md) provides reusable building
blocks and the [API reference](api.md) documents the public authoring interfaces.
Once a model is constructed, the same
[SciML simulation](@ref sciml_box_model_example) and
[diagnostics](@ref biogeochemical_diagnostics_guide) concepts apply.
If you are contributing to Agate's implementation, follow the
[contributor guide](contributing.md).
