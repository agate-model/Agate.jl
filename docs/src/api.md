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
`NutrientLimitation(FrankTNorm(); ...)` uses the Frank t-norm's declared `sharpness` parameter requirement.
`FrankTNorm()` names the formulation; `Agate.Library.Nutrients.frank_tnorm` is the numerical
kernel. Processes and factors use `bindings=(...)` to connect local requirements
to model parameters. Without an explicit binding, Agate uses the requirement name.
A `Symbol` can redirect several requirements to one parameter. A one-level qualifier
map handles repeated requirements such as source-specific remineralization. Formulations and factors are extended through Julia methods.
`Light` and `Temperature` accept custom `AbstractFormulation` subtypes with declared
`parameter_requirements` and a `factor_value` method. The wrappers resolve the
environmental inputs and model parameter bindings. The
[custom light](@ref custom_photoinhibition_example) and
[custom temperature](@ref custom_temperature_response_example) examples demonstrate
this interface with runnable box models. Use `AbstractFactor` when an additional
input or nested factor contract is needed. Custom process topologies use
`Processes.process_facts` and `Compilation.process_rate_specs` to participate in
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

`ModelDefinition(; components, processes, parameter_definitions)` collects the model’s declarations.
The `parameter_definitions` block separates runtime process parameters from construction-only inputs.
Scientific requirements and realized process applicability determine `Parameter` vector or matrix storage
automatically, so runtime parameters never restate axes. `ConstructionParameter` values feed
`DerivedDefault` calculations during construction and subsequent trait evaluations;
construction vectors declare their own axis, such as `axes=:consumer`, `axes=:resource`,
or `axes=:plankton` for all SizeClasses. Family-level properties that affect
the realized model but are not inputs to an individual process equation use
`ModelSetting`. A process or factor connects its requirements to model parameters through `bindings=`.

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
(`agate.model_recipe.v0.4`) records the family, **named variant**, canonical PFT realization,
parameter and setting overrides, sinking configuration, and bottom state. The selected
`recipe.variant` participates in equality and content hashing. The JSON key remains
`"formulation"` so existing files retain their hashes. Existing `v0.3` recipes import as
`:default` and can be exported using `v0.4`. The selected provider supplies the scientific
definitions on replay; the Julia environment identifies their implementation. `ModelManifest`
records resolved values in `manifest.parameter_values`, including construction inputs.
`bgc.parameters` contains only the values used at runtime.

External packages implement `AbstractModelFamily`, `component_definitions`, `process_definitions`,
`parameter_definitions`, and `family_id`. To provide another variant, extend
`ModelFamilies.select_variant` to return a family variant with the **same** `family_id`:

```julia
function Agate.ModelFamilies.select_variant(::MyFamily, ::Val{:alternative})
    return MyFamily{:alternative}()
end
```

Each variant supplies its own process definitions, parameter defaults and
`setting_definitions`. Scientific `ModelSetting` values (for example, elemental or diagnostic
ratios) are separate from process parameters. Constructors translate package-specific keywords
into `plankton_pfts`, `parameter_overrides`, and `setting_overrides`, and call
`Construction.construct(family; variant=:alternative, ...)`. A package may expose this as
`MyModel.construct(:alternative)`. `construct_plus_recipe` captures the choice;
`construct(family, recipe)` and `construct_plus_manifest` replay it. Select differentiable
inputs from the reconstructed model with `active_parameters`. `plankton_realization` supports the
same `variant` keyword for named PFT size structures. `recipe_schema` reports the
serialization version, and `import_recipe(path)` reads stored model configurations.

```@docs
Agate.ModelFamilies.ModelSetting
Agate.ModelFamilies.setting_definitions
Agate.ModelFamilies.select_variant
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
Agate.ModelFamilies.component_definitions
Agate.ModelFamilies.default_plankton_pfts
Agate.ModelFamilies.process_definitions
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
Agate.Introspection.runtime_parameter_names
Agate.Introspection.parameter_domains
Agate.Introspection.pfts
Agate.Introspection.plankton_tracers
Agate.Introspection.plankton_diameters
Agate.Introspection.nonplankton_tracers
Agate.Introspection.tracer_groups
Agate.Introspection.interaction_matrix
Agate.Introspection.realized_rate_records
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

### Selecting parameters of a constructed model

Use `active_parameters` to select the inputs of a configured model. Select all
applicable entries with `true`, individual SizeClasses with tuples of symbols,
individual matrix entries with row-column pairs, and allometric coefficients
with named tuples of coefficient names set to `true`.

```julia
using Agate: Onyx
using Agate.Runtime: active_parameters, realize_parameters, parameterized

bgc = Onyx.construct()
active = active_parameters(
    bgc;
    maximum_growth_rate=(; prefactor=true, exponent=true),
    optimum_predator_prey_ratio=true,
    detritus_remineralization=true,
)
runtime_values = realize_parameters(active, active.values)
runtime = parameterized(bgc, runtime_values; active_parameters=active)
```

The selection works on directly authored models, named families and models
constructed from recipes. Allometric coefficients apply to SizeClasses governed
by the selected law; explicit numerical overrides remain fixed. Construction
traits follow their declared scientific axes and live derived outputs. For example:

```julia
using Agate.Parameters: ConstructionParameter

optimum_predator_prey_ratio = ConstructionParameter(10.0; axes=:consumer)
protection = ConstructionParameter(0.0; axes=:resource)
```

`optimum_predator_prey_ratio=true` selects each consumer independently and
`protection=true` selects the resources. `DerivedDefault` declares dependencies as a
plain tuple of names. Shared inputs span the applicable axes of their live outputs.
Model authors choose their own parameter names; `AllometricPalatability(; ratio=:preferred_ratio)`
binds a different name to its predator-ratio input.

### Numerical evaluation and gradients

All selections return an `ActiveParameterSet`. For direct runtime selections,
`active.parameter_map` is `identity` and the selected values are already in runtime
order. Pass them directly to `parameterized` or `ode_problem`:

```julia
active = active_parameters(bgc; maximum_growth_rate=(:P_1,))
runtime = parameterized(bgc, copy(active.values); active_parameters=active)
```

The set's `labels` and `values` describe the independent inputs in selection
order. When these inputs govern an allometric law or a live derived default,
`realize_parameters(active, input_values)` evaluates the parameter map and checks
runtime domains and coupled constraints. The resulting vector follows
`active.runtime_parameters.labels`. Pass this runtime vector, rather than the
independent inputs, to `parameterized` or `ode_problem` with the same active set.
Select a derived output directly or select its independent inputs.

For a non-identity parameter map, `active.parameter_map` supports Enzyme
differentiation with runtime activity enabled. It accepts a one-based vector
with the same floating-point element type as `active.values`. For reverse mode,
first compute the runtime objective gradient, then differentiate the weighted sum
of the realised parameters with the gradient held fixed. Custom numerical derivers treat dependency values and retained context
as read-only. Prepare the selection on the original CPU model; the numerical
runtime representation is separate from the host parameter input metadata.

See the [forward-mode box model](@ref forward_mode_ad_onyx_sensitivity_example),
[forward-mode column](@ref forward_mode_ad_column_example) and
[reverse-mode column](@ref reverse_mode_ad_column_example) for complete workflows.

```@docs
Agate.Runtime.active_parameters
Agate.Runtime.ActiveParameterSet
Agate.Runtime.realize_parameters
Agate.Runtime.parameterized
```

## Extensions and integrations

### Custom processes and factors

Extend [`process_facts`](@ref Agate.Processes.process_facts) and
[`process_rate_specs`](@ref Agate.Compilation.process_rate_specs) to define a custom process.
Each realized rate is represented by a [`RateSpec`](@ref Agate.Compilation.RateSpec).
Parameterized processes use `process_parameter_operands` to resolve their
operands. Custom factors declare their inputs and evaluate them with
`factor_value`. A `FactorProcessRequirement(:maximum_rate)` input reads the enclosing
process's `maximum_rate` requirement, respecting the process's authored parameter binding.
Inputs are supplied in `factor_inputs` tuple order, followed by a tuple of nested
factors when present, then the factor's own parameter requirements in declaration order.
See [Implementing a custom light response](@ref custom_photoinhibition_example)
for a new formulation, and [Implementing a custom temperature response](@ref custom_temperature_response_example)
for coupled parameter bounds in a runnable model.
The following docstrings describe the extension contracts, including analytical
specific rates for custom formulations.

```@docs
Agate.Processes.CanonicalProcess
Agate.Processes.process_id
Agate.Processes.ParameterRequirement
Agate.Processes.parameter_requirements
Agate.Processes.parameter_order_constraints
Agate.Processes.process_facts
Agate.Processes.FactorDriver
Agate.Processes.FactorComponent
Agate.Processes.FactorPlanktonState
Agate.Processes.FactorProcessRequirement
Agate.Processes.factor_inputs
Agate.Processes.factor_subfactors
Agate.Processes.factor_applicable
Agate.Processes.factor_value
Agate.Compilation.CompileContext
Agate.Compilation.process_rate_specs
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
