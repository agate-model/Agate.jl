# [Configuring existing models](@id configuring_models_guide)

Model packages such as [Onyx.jl](@ref Onyx) and
[FrankenLOBSTER.jl](@ref FrankenLOBSTER) expose constructors for ready-to-run
scientific models. Start with the package's default model, then supply only the
choices needed for your experiment. This workflow includes changing scientific
interactions and traits as well as numerical parameter values.

## Start with an existing model

The default Onyx model can be constructed without writing a model definition:

```julia
using Onyx
bgc = Onyx.construct()
```

Follow the [Quick start](@ref) to run this model with OceanBioME, or use the
[SciML box-model example](@ref sciml_box_model_example) for a standalone ODE.
FrankenLOBSTER provides a separate constructor for plankton intended to be
combined with OceanBioME's LOBSTER model; see its
[model overview](@ref FrankenLOBSTER) and
[runnable coupled example](@ref frankenlobster_example).

## Change biological parameters and interactions

The `parameters` keyword accepts named overrides. For example, Onyx lets you
change the preferred predator-to-prey diameter ratio for its two default
zooplankton size classes:

```julia
bgc = Onyx.construct(; parameters=(optimum_predator_prey_ratio=(Z_1=5.0, Z_2=5.0),))
```

Other parameter values remain at their defaults. The
[predator-prey palatability example](@ref predator_prey_palatability_example)
also compares an explicitly specified interaction matrix with the default
allometric interaction rule. For size-dependent trait values, see
[Allometric parameters](@ref allometric_relationships_example).

## Change plankton sizes and functional types

Onyx groups its `size_structure` choices by ecological role. Each named PFT
can be given explicit diameters or a range specification:

```julia
size_structure = (;
    phytoplankton=(P=(n=3, min_esd=1.0, max_esd=10.0, spacing=:log),),
    zooplankton=(Z=[10.0, 32.0, 100.0],),
)
bgc = Onyx.construct(; size_structure)
```

The [Size structure example](@ref size_structure_example) shows the resulting
tracers and diameters in a simulation. The
[Named PFTs example](@ref named_pfts_example) changes light-response traits for
distinct phytoplankton groups. The distinction between omitted defaults,
explicit removals, and provider-specific role support is documented in
[PFT size specifications](@ref pft-size-specifications).

## Inspect and reproduce a configuration

Use Agate's [introspection API](api.md) to inspect the constructed model. For
example, `tracer_names(bgc)` and `plankton_diameters(bgc)` report its realized
tracers and sizes. [Saving and replaying model configurations](@ref export_model_recipe)
shows how `construct_plus_recipe` and an exported recipe preserve the selected
construction inputs.

Some providers, including FrankenLOBSTER, also expose `settings` for model-level
properties distinct from biological `parameters`; consult their
[constructor documentation](@ref FrankenLOBSTER) for supported keywords and
scientific formulations. For downstream analysis, see
[biogeochemical diagnostics](@ref biogeochemical_diagnostics_guide),
[forward-mode sensitivity](@ref forward_mode_ad_onyx_sensitivity_example), and
[reverse-mode sensitivity](@ref reverse_mode_ad_onyx_sensitivity_example).

To create a new scientific model rather than configure an existing provider, see
[Defining models](@ref defining_models_guide).
