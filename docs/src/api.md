# API reference

## Direct model construction

`ModelDefinition` is the scientific model-definition container. Direct construction realizes intrinsic component size structure, resolves process-owned parameter slots and required drivers, and compiles runtime tracer equations during setup.

```@docs
Agate.Construction.construct
Agate.ModelDefinition
```

### Backend lifecycle

Construction separates scientific meaning, realized topology, labelled parameter storage, and
runtime execution. After `ParameterPlan`, parameter-value realization and equation compilation are
independent setup branches: compilation uses canonical bindings plus the realized layout and plan,
not the materialized parameter values. The branches meet when `AgateBGC` is assembled.

```text
                       ModelDefinition
        authored components / processes / parameters
                              |
                              v
                 CanonicalModelDefinition
            validated scientific semantics
                              |
                              v
                       ModelLayout
            realized entities / tracers / topology
                              |
                              v
                      ParameterPlan
          axes / labels / parameter storage plan
                       /             \
                      /               \
                     v                 v
       resolved parameter values    CompileContext
                     |                 |
                     v                 v
       runtime parameter values     RateSpec tuple
                     |                 |
                     |                 v
                     |          static tendency IR
                     |                 |
                      \               /
                       \             /
                        v           v
                           AgateBGC
```

Canonicalization establishes scientific meaning. Model realization establishes named topology.
Parameter planning establishes labelled storage. Runtime indices and array positions implement
those named structures.

### [PFT size specifications](@id pft-size-specifications)

A PFT is identified by its name; its `size_structure` supplies the diameters of its
SizeClasses. All diameters are equivalent spherical diameters (ESD), and every realized
SizeClass has a positive, finite diameter.

| Specification                                            | Interpretation                                  |
|:-------------------------------------------------------- |:----------------------------------------------- |
| `small = [4.0]`                                          | One SizeClass with ESD 4                        |
| `small = [2.0, 4.0]`                                     | Two explicitly sized classes (sorted ascending) |
| `small = (n=3, min_esd=1.0, max_esd=10.0, spacing=:log)` | Three SizeClasses spanning the diameter bounds  |
| `small = 0`                                              | Remove this PFT                                 |
| `P = 0`                                                  | Remove an entire plankton group                 |
| `small = 1` or `small = nothing`                         | Invalid; specify `[diameter]` for one class     |
| `small = (n=0, ...)` or `small = (n=1, ...)`             | Invalid; diameter ranges require `n >= 2`       |

#### Overriding model-family defaults

**Omitted keys inherit defaults; `0` explicitly removes them.** This applies to both
plankton groups and individual PFTs. For example, suppose a model family supplies these
named PFT defaults through `ModelFamilies.default_plankton_pfts`:

```julia
# Example family defaults
(P=(small=[2.0], large=[10.0]), Z=(; grazer=[20.0]))
```

The following are four independent `plankton_pfts` overrides for that family:

```julia
# Use all defaults.
plankton_pfts = (;)

# Change one PFT; keep the default large phytoplankton and zooplankton.
plankton_pfts = (; P=(; small=[4.0]))

# Remove only the large phytoplankton PFT.
plankton_pfts = (; P=(; large=0))

# Remove the entire zooplankton group; keep the default phytoplankton.
plankton_pfts = (; Z=0)
```

Pass any of these to `Construction.construct(family; plankton_pfts)` or
`Construction.construct_plus_recipe(family; plankton_pfts)`. An empty nested group
mapping such as `P=(;)` also leaves that group's defaults unchanged. You can add a new
named PFT by supplying its explicit diameters. When a family does not define named PFT
defaults, specifying PFTs for a group replaces that component's intrinsic size structure;
unspecified groups inherit their intrinsic structures if available.

Family providers declare named defaults using, for example:

```julia
function Agate.ModelFamilies.default_plankton_pfts(::MyFamily)
    return (P=(small=[2.0], large=[10.0]), Z=(; grazer=[20.0]))
end
```

`plankton_realization(family, size_structure)` maps user-facing role names (for example,
`phytoplankton` and `zooplankton`) to the corresponding logical components; it accepts
partial role mappings and `0` in the same way. Construction resolves the defaults,
validates diameters, and records the **complete resolved configuration** in recipes,
so replay preserves explicitly removed groups and PFTs.

**Definition versus realization:** Omitting `size_structure` from a `Plankton` component
leaves an *unspecified size structure* in the model definition. No SizeClass is
realized until construction supplies explicit diameters:

```julia
P = Plankton(; states=(carbon=:carbon,), reference_state=:carbon)
# When the component in `definition` is named P:
plankton_pfts = (; P=(; small=[4.0]))
```

A component with an unspecified size structure requires a valid PFT specification or
`P=0` at construction. `small=nothing` inside a `plankton_pfts` mapping is invalid.

### Components

```@docs
Agate.Components.Plankton
Agate.Components.Pool
Agate.Components.element
Agate.Components.states
Agate.Components.reference_state
Agate.Components.variable_states
Agate.Components.state_element
Agate.Components.size_structure
Agate.Components.composition
Agate.Components.component_entities
Agate.Components.component_state_tracers
Agate.Components.component_tracers
Agate.Components.component_diameters
Agate.Components.state_tracers
Agate.Components.state_tracer
```

Implicit composition is declared once on `Plankton`, e.g.
`composition=(nitrogen=:nitrogen_to_carbon,)`; the parameter is plankton/size-class indexed.
Living-prey consumers with implicit composition assimilate conservatively when their realized
ratios match every prey, including across size classes and active-parameter updates. Material-pool
consumers currently use explicit elemental inventories. For inference, matching ratios must
be derived from a shared fitted variable: identical parameter names still have separate
entity-indexed entries. Direct ODE parameter updates must preserve this equality too.

### Processes and factors

Formulations are authored as concrete scientific objects, for example `Light(Smith(); driver=:PAR)`
and `Consumption(HeterotrophicConsumption(); ...)`. Numerical scientific parameters are defined in
the model parameter system; for example
`NutrientLimitation(FrankTNorm(); ...)` uses the Frank t-norm's declared `sharpness` parameter slot.
`FrankTNorm()` names the formulation; `Agate.Library.Nutrients.frank_tnorm` is the numerical
kernel. Parameterized nodes bind their formulation-local slots directly to model-level parameter
names with `bindings=(...)`. Omitted slots bind by the same name; a `Symbol` explicitly renames
or shares one parameter, while a one-level qualifier map handles repeated slots such as
source-specific remineralization. Formulations and factors are extended through Julia methods. Custom process topologies can
extend Agate through the narrow
`Processes.process_facts` and `Compilation.process_rates` hooks, keeping custom topology in the
same validation, canonicalization, and construction pipeline as built-in processes.

#### Formulations

```@docs
Agate.Processes.AbstractFormulation
Agate.Processes.Smith
Agate.Processes.Geider
Agate.Processes.ExponentialSaturation
Agate.Processes.Monod
Agate.Processes.InhibitedMonod
Agate.Processes.Parker1993
Agate.Processes.NormalizedDroop
Agate.Processes.QuotaRegulatedMonod
Agate.Processes.Liebig
Agate.Processes.FrankTNorm
Agate.Processes.Q10
Agate.Processes.PreferentialGrazing
Agate.Processes.LinearGrazing
Agate.Processes.HeterotrophicConsumption
Agate.Processes.LinearMortality
Agate.Processes.QuadraticMortality
Agate.Processes.LinearRemineralization
```

#### Processes, factors, and products

```@docs
Agate.Processes.AbstractProcess
Agate.Processes.AbstractFactor
Agate.Processes.Growth
Agate.Processes.Light
Agate.Processes.NutrientResponse
Agate.Processes.QuotaResponse
Agate.Processes.NutrientLimitation
Agate.Processes.Temperature
Agate.Processes.NutrientUptake
Agate.Processes.Consumption
Agate.Processes.Grazing
Agate.Processes.Mortality
Agate.Processes.Products
Agate.Processes.Remineralization
Agate.Processes.formulation
Agate.Processes.factors
Agate.Processes.participants
Agate.Processes.authored_parameter_bindings
```

### Parameter definitions

The keyed parameter block separates runtime process parameters from construction-only inputs.
Scientific slots and realized process applicability determine `Parameter` vector or matrix storage
automatically, so runtime parameters never restate axes. `ConstructionParameter` values feed
`DerivedDefault` calculations during construction and subsequent trait evaluations;
shaped construction parameters use the global
`axes=:plankton` construction domain. Family-level scientific properties that affect the realized model but are not inputs to an
individual process equation use `ModelSetting` instead. Scientific slot-to-parameter relationships are authored
beside the process or factor through `bindings=`.

```@docs
Agate.Parameters.Parameter
Agate.Parameters.ConstructionParameter
Agate.Parameters.AbstractDefaultProvider
Agate.Parameters.DerivedDefault
Agate.Parameters.derive_default
Agate.Parameters.NoDefault
Agate.Parameters.DiameterIndexedVectorDefault
Agate.Parameters.AllometricPalatability
Agate.Parameters.BroadcastConsumerAcrossResources
```

### Box model simulations

See [Running a box model with SciML](@ref sciml_box_model_example) for a complete workflow.

```@docs
Agate.Runtime.ode_problem
```

### Biogeochemical diagnostics

See [Biogeochemical diagnostics](@ref biogeochemical_diagnostics_guide) for usage, scientific definitions and output conventions.

```@docs
Agate.Diagnostics.biogeochemical_diagnostics
Agate.Diagnostics.biogeochemical_fields
Agate.Diagnostics.diagnostic_terms
Agate.Diagnostics.process_terms
```

### Construction-trait sensitivity

Agate supports differentiation with respect to continuous construction traits,
automatically propagating their influence through derived runtime parameters to model
objectives. Select traits with `active_traits` from a `ModelDefinition`, a family
configuration, or a family and recipe. Scalar traits are selected with `true` and
vector traits with realized SizeClass symbols. The resulting trait set includes all
applicable runtime entries of the declared `DerivedDefault` outputs, collects shared
outputs once, and retains explicitly overridden outputs as fixed parameters. Trait
labels follow input selection order; runtime labels follow the corresponding active
parameter set. The model structure is fixed across trait evaluations.

```julia
using Agate.Construction: active_traits, realize_trait_parameters
using Agate.Runtime: ode_problem

# family and recipe specify the fixed scientific configuration;
# initial_conditions, tspan and auxiliary specify the box-model experiment.
traits = active_traits(
    family,
    recipe;
    trait_selection=(specificity=(:Z_1,), optimum_predator_prey_ratio=(:Z_1,)),
)
tau = copy(traits.values)
p = realize_trait_parameters(traits, tau)
prob = ode_problem(
    traits.bgc,
    initial_conditions,
    tspan;
    p,
    active_parameters=traits.active_parameters,
    auxiliary,
)
```

For subsequent trait vectors, call `realize_trait_parameters(traits, tau)` before
remaking the ODE problem with the resulting `p`. Each call checks finite trait values,
declared runtime parameter domains and coupled constraints. Model providers or
optimization setups specify biological bounds on the construction traits.
The supported AD path uses Enzyme with `set_runtime_activity(Reverse)`.
`traits.parameter_map` is the numerical map for an already checked, one-based trait
vector with the same floating-point element type as `traits.values`. Recompute the
runtime objective gradient at each current `p`, then differentiate the weighted sum
of `parameter_map(tau)` with those runtime gradient weights held fixed. This applies
the chain rule without recompiling model equations. Custom numerical derivers must
support Enzyme differentiation and treat dependency values and retained context as read-only.
The original configuration and recipe retain their baseline scientific meaning;
updated trait vectors are independent inference inputs.
See the [reverse-mode AD sensitivity example](@ref reverse_mode_ad_onyx_sensitivity_example)
for an end-to-end Onyx construction-trait gradient and finite-difference comparison.

```@docs
Agate.Construction.active_traits
Agate.Construction.ActiveTraitSet
Agate.Construction.realize_trait_parameters
```

### Custom process and factor extension

Extend [`process_facts`](@ref Agate.Processes.process_facts) and
[`process_rates`](@ref Agate.Compilation.process_rates) to define a custom process.
Each realized rate is represented by a [`RateSpec`](@ref Agate.Compilation.RateSpec).
Parameterized processes use `process_parameter_operands` to resolve their operands.
Custom factors declare their inputs and evaluate them with `factor_value`.
The following docstrings describe the extension contracts, including analytical
specific rates for custom formulations.

```@docs
Agate.Processes.CanonicalProcess
Agate.Processes.process_id
Agate.Processes.ParameterSlot
Agate.Processes.parameter_slots
Agate.Processes.process_facts
Agate.Processes.FactorDriver
Agate.Processes.FactorComponent
Agate.Processes.FactorPlanktonState
Agate.Processes.factor_inputs
Agate.Processes.factor_subfactors
Agate.Processes.factor_applicable
Agate.Processes.factor_value
Agate.Compilation.CompileContext
Agate.Compilation.process_rates
Agate.Compilation.RateSpec
Agate.Compilation.process_parameter_operands
Agate.Processes.specific_rate_roles
Agate.Processes.process_specific_rate
```

## Named families, recipes, and replay

Named model families use the same process compiler as direct definitions. A `ModelRecipe`
(`agate.model_recipe.v0.4`) records the family, **named formulation**, canonical PFT realization,
parameter and setting overrides, sinking configuration, and bottom state. Formulation identity
participates in recipe equality and content hashing. Existing `v0.3` recipes import as
`:default` and can be exported using `v0.4`. The selected provider supplies the scientific
definitions on replay; the Julia environment identifies their implementation. `ModelManifest`
records resolved parameters and model settings.

External packages implement `AbstractModelFamily`, `default_components`, `default_processes`,
`parameter_definitions`, and `family_id`. To provide another formulation, extend
`ModelFamilies.select_formulation` to return a family variant with the **same** `family_id`:

```julia
function Agate.ModelFamilies.select_formulation(::MyFamily, ::Val{:alternative})
    return MyFamily{:alternative}()
end
```

Each variant supplies its own process definitions, parameter defaults and
`setting_definitions`. Scientific `ModelSetting` values (for example, elemental or diagnostic
ratios) are separate from process parameters. Constructors translate package-specific keywords
into `plankton_pfts`, `parameter_overrides`, and `setting_overrides`, and call
`Construction.construct(family; formulation=:alternative, ...)`. A package may expose this as
`MyModel.construct(:alternative)`. `construct_plus_recipe` captures the choice;
`construct(family, recipe)` and `construct_plus_manifest` replay it; `active_traits` selects
the same scientific provider for sensitivity analysis. `plankton_realization` supports the
same `formulation` keyword for named PFT size structures. `recipe_schema` reports the
serialization version, and `import_recipe(path)` reads stored model configurations.

```@docs
Agate.ModelFamilies.ModelSetting
Agate.ModelFamilies.setting_definitions
Agate.ModelFamilies.select_formulation
Agate.Construction.ModelRecipe
Agate.Construction.ModelManifest
Agate.Construction.construct_plus_manifest
Agate.Construction.capture_model_recipe
Agate.Construction.recipe_schema
Agate.Construction.resolve_construction_scalar_type
Agate.Introspection.model_settings
Agate.Construction.family_id
Agate.Construction.encode_recipe
Agate.Construction.decode_recipe
Agate.Construction.export_recipe
Agate.Construction.import_recipe
Agate.ModelFamilies.AbstractModelFamily
Agate.Parameters.parameter_definitions
Agate.ModelFamilies.default_components
Agate.ModelFamilies.default_plankton_pfts
Agate.ModelFamilies.default_processes
```

## OceanBioME NPD integration

`Agate.Integrations.NPDPlankton` adapts a compiled Agate plankton runtime to OceanBioME's
`NutrientsPlanktonDetritus` interface. It maps Agate's living-tracer tendencies, nutrient
uptake and detritus/waste exchanges onto OceanBioME's existing hooks. Its
`owned_components` specify the living tracers contributed by Agate;
`nutrient_tracers` and `consumed_detritus` identify native NPD components, and
`exchange_tracers` names the three channels `:solid`, `:dissolved`, and
`:inorganic` (use `nothing` for an unused channel). The constructor checks that
all nonzero compiled tendencies have exactly one destination and that supplied
settings agree with the runtime's resolved family settings. Agate nutrient tracers
may be a subset of OceanBioME's native nutrients; unconfigured NO₃/NH₄ uptake
is zero. Native nutrient and detritus compatibility is checked when the composed
NPD model's tracer set is requested.
The [FrankenLOBSTER model](@ref FrankenLOBSTER) supplies a ready-to-use example.

```@docs
Agate.Integrations.NPDPlankton
Agate.Integrations.construct_npd_plankton
Agate.Integrations.construct_npd_plankton_plus_recipe
Agate.Integrations.npd_configuration
```

## Introspection

```@docs
Agate.Introspection.model_summary
Agate.Introspection.describe
Agate.Introspection.tracer_names
Agate.Introspection.tracer_indices
Agate.Introspection.auxiliary_field_names
Agate.Introspection.parameter_names
Agate.Introspection.parameter_domains
Agate.Introspection.pfts
Agate.Introspection.plankton_tracers
Agate.Introspection.plankton_diameters
Agate.Introspection.nonplankton_tracers
Agate.Introspection.tracer_groups
Agate.Introspection.interaction_matrix
Agate.Introspection.realized_rates
```

### Interaction matrix introspection

```julia
using Agate
using Onyx
using Agate.Introspection

bgc = Onyx.construct()
pal = interaction_matrix(bgc, :palatability_matrix)

pal.rows
pal.columns
pal.matrix
```
