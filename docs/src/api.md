# API reference

This reference lists Agate's scientific constructors, model-family interfaces,
runtime utilities and extension methods. For worked examples, see
[Defining models](@ref defining_models_guide) or
[Configuring existing models](@ref configuring_models_guide).

## Scientific model definitions

### Model construction

`ModelDefinition` contains the components, processes and parameters of a
scientific model. Construction realizes intrinsic size structure, resolves
process parameters and environmental drivers, and compiles tracer equations.
See [scientific model concepts](scientific_model_concepts.md) for the meaning of
these declarations and [Architecture](architecture_overview.md) for the
construction pipeline.

```@docs
Agate.Construction.construct
Agate.ModelDefinition
```

### [PFT size specifications](@id pft-size-specifications)

A plankton functional type (PFT) can contain one or more size classes.
See the [Size structure example](@ref size_structure_example) for configuring
diameters, overriding defaults, and removing PFTs in an existing model.
For their role in defining new models, see
[Scientific model concepts](@ref scientific_model_concepts_guide).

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

### Processes, factors and formulations

Formulations are concrete scientific objects, such as
`Light(Smith(); driver=:PAR)` and `Consumption(HeterotrophicConsumption(); ...)`.
Numerical parameters are defined in the model parameter system. For example,
`NutrientLimitation(FrankTNorm(); ...)` uses the Frank t-norm's declared `sharpness` parameter slot.
`FrankTNorm()` names the formulation; `Agate.Library.Nutrients.frank_tnorm` is the numerical
kernel. Parameterized nodes bind their formulation-local slots directly to model-level parameter
names with `bindings=(...)`. Omitted slots bind by the same name; a `Symbol` explicitly renames
or shares one parameter, while a one-level qualifier map handles repeated slots such as
source-specific remineralization. Formulations and factors are extended through Julia methods.
`Light` and `Temperature` accept custom `AbstractFormulation` subtypes with declared
`parameter_slots` and a `factor_value` method. The wrappers resolve the
environmental inputs and model parameter bindings. The
[custom light](@ref custom_photoinhibition_example) and
[custom temperature](@ref custom_temperature_response_example) examples demonstrate
this interface with runnable box models. Use `AbstractFactor` when an additional
input or nested factor contract is needed. Custom process topologies use
`Processes.process_facts` and `Compilation.process_rates` to participate in
the same validation, canonicalization and construction pipeline as built-in
processes.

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
Agate.Processes.IvlevGrazing
Agate.Processes.LinearGrazing
Agate.Processes.LinearMortality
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

### Parameters and defaults

The keyed parameter block separates runtime process parameters from construction-only inputs.
Scientific slots and realized process applicability determine `Parameter` vector or matrix storage
automatically, so runtime parameters never restate axes. `ConstructionParameter` values feed
`DerivedDefault` calculations during construction and subsequent trait evaluations;
construction vectors declare their own axis, such as `axes=:consumer`, `axes=:resource`,
or `axes=:plankton` for all SizeClasses. Family-level properties that affect
the realized model but are not inputs to an individual process equation use
`ModelSetting`. Slot-to-parameter relationships are authored beside each
process or factor through `bindings=`.

```@docs
Agate.Parameters.Parameter
Agate.Parameters.ConstructionParameter
Agate.Parameters.AbstractDefaultProvider
Agate.Parameters.DerivedDefault
Agate.Parameters.derive_default
Agate.Parameters.prepare_default
Agate.Parameters.NoDefault
Agate.Parameters.DiameterIndexedVectorDefault
Agate.Parameters.AllometricPalatability
Agate.Parameters.BroadcastConsumerAcrossResources
```

The [Derived interaction parameters](@ref derived_interaction_parameters_example)
example uses `prepare_default` to implement a size-selective matrix in a
complete grazing model.

## Model families and reproducible configurations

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

## Simulation and model inspection

### Box-model simulations

See [Onyx in a SciML box model](@ref sciml_box_model_example) for a complete workflow.

```@docs
Agate.Runtime.ode_problem
```

### Biogeochemical diagnostics

See [Biogeochemical diagnostics](@ref biogeochemical_diagnostics_guide)
for usage, scientific definitions and output conventions.

```@docs
Agate.Diagnostics.biogeochemical_diagnostics
Agate.Diagnostics.biogeochemical_fields
Agate.Diagnostics.diagnostic_terms
Agate.Diagnostics.process_terms
```

### Introspection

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

#### Interaction matrix introspection

```julia
using Agate
using Agate: Onyx
using Agate.Introspection

bgc = Onyx.construct()
pal = interaction_matrix(bgc, :palatability_matrix)

pal.rows
pal.columns
pal.matrix
```

## Sensitivity analysis

### Scientific inputs

Agate supports differentiation with respect to allometric coefficients, construction
traits and ordinary runtime parameters through a common scientific input vector.
`active_traits` accepts a `ModelDefinition`, a family configuration, or a family and
recipe. Select all applicable entries with `true`, individual vector entries with
SizeClass symbols, matrix entries with row-column pairs, and allometric coefficients
with named tuples of coefficient names set to `true`.

```julia
using Agate: Onyx
using Agate.Construction: active_traits, realize_trait_parameters

traits = active_traits(
    Onyx.OnyxFamily();
    trait_selection=(;
        maximum_growth_rate=(; prefactor=true, exponent=true),
        optimum_predator_prey_ratio=true,
        detritus_remineralization=true,
    ),
)
p = realize_trait_parameters(traits, traits.values)
```

Allometric coefficients apply to SizeClasses governed by the corresponding law;
explicit numerical overrides remain fixed. The trait set also includes applicable
runtime entries of live `DerivedDefault` outputs, collecting shared outputs once.
Construction vectors use their declared scientific axis. For example:

```julia
using Agate.Parameters: ConstructionParameter

optimum_predator_prey_ratio = ConstructionParameter(10.0; axes=:consumer)
protection = ConstructionParameter(0.0; axes=:resource)
```

Then `optimum_predator_prey_ratio=true` selects each consumer independently and
`protection=true` selects the resources. `DerivedDefault` declares dependencies as a
plain tuple of names. Shared construction inputs span the matching axes of their
outputs; selection follows the outputs that remain derived. Model authors choose their
own parameter names; `AllometricPalatability(; ratio=:preferred_ratio)` binds a different
name to its predator-ratio input.

The input vector follows the selection order, while the runtime vector follows
`traits.active_parameters`. The same map supports family recipes and external model
providers, and the model structure remains fixed across evaluations.

```julia
using Agate.Runtime: ode_problem

# initial_conditions, tspan and auxiliary specify the box-model experiment.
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
optimization setups specify biological bounds on the scientific inputs.
Enzyme differentiates the numerical map with runtime activity enabled.
`traits.parameter_map` is the numerical map for an already checked, one-based trait
vector with the same floating-point element type as `traits.values`. Recompute the
runtime objective gradient at each current `p`, then differentiate the weighted sum
of `parameter_map(tau)` with those runtime gradient weights held fixed. This
vector-Jacobian product returns a gradient in `traits.labels` order, including
allometric coefficients and construction traits, without recompiling model equations.
Custom numerical derivers must support Enzyme differentiation and treat dependency
values and retained context as read-only.
The original configuration and recipe retain their baseline scientific meaning;
updated trait vectors are independent inference inputs.
See the [reverse-mode column example](@ref reverse_mode_ad_column_example) for
differentiating an ecological objective and the
[forward-mode column example](@ref forward_mode_ad_column_example) for a
finite-difference comparison of Onyx construction-trait sensitivities.

```@docs
Agate.Construction.active_traits
Agate.Construction.ActiveTraitSet
Agate.Construction.realize_trait_parameters
```

## Extensions and integrations

### Custom processes and factors

Extend [`process_facts`](@ref Agate.Processes.process_facts) and
[`process_rates`](@ref Agate.Compilation.process_rates) to define a custom process.
Each realized rate is represented by a [`RateSpec`](@ref Agate.Compilation.RateSpec).
Parameterized processes use `process_parameter_operands` to resolve their
operands. Custom factors declare their inputs and evaluate them with
`factor_value`. A `FactorProcessParameter(:maximum_rate)` input reads the enclosing
process's `maximum_rate` slot, respecting the process's authored parameter binding.
Inputs are supplied in `factor_inputs` tuple order, followed by a tuple of nested
factors when present, then the factor's own parameter slots in declaration order.
See [Implementing a custom light response](@ref custom_photoinhibition_example)
for a new formulation, and [Implementing a custom temperature response](@ref custom_temperature_response_example)
for coupled parameter bounds in a runnable model.
The following docstrings describe the extension contracts, including analytical
specific rates for custom formulations.

```@docs
Agate.Processes.CanonicalProcess
Agate.Processes.process_id
Agate.Processes.ParameterSlot
Agate.Processes.parameter_slots
Agate.Processes.parameter_ordered_slots
Agate.Processes.process_facts
Agate.Processes.FactorDriver
Agate.Processes.FactorComponent
Agate.Processes.FactorPlanktonState
Agate.Processes.FactorProcessParameter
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

### OceanBioME NPD integration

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
For a model example, see [FrankenLOBSTER](@ref FrankenLOBSTER).
The [coupling reference](@ref frankenlobster_coupling_reference) covers the
tracer and waste-flux contracts.

```@docs
Agate.Integrations.NPDPlankton
Agate.Integrations.construct_npd_plankton
Agate.Integrations.construct_npd_plankton_plus_recipe
Agate.Integrations.npd_configuration
```

## Supporting numerical utilities

The [Scientific formulation library](library.md) gives the equations and
parameter definitions for Agate's built-in numerical formulations.

### Allometric parameter and interaction utilities

```@docs
Agate.Library.Allometry.AbstractParamDef
Agate.Library.Allometry.ConstantParam
Agate.Library.Allometry.AllometricParam
Agate.Library.Allometry.PalatabilityPreyParameters
Agate.Library.Allometry.PalatabilityPredatorParameters
Agate.Library.Allometry.allometric_scaling_power
Agate.Library.Allometry.allometric_palatability_unimodal
Agate.Library.Allometry.palatability_matrix_allometric_axes
```

### Light forcing convenience interface

```@docs
Agate.Library.Light.CyclicalPAR
```
