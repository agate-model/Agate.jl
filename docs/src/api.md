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
       runtime parameter values     FluxSpec tuple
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
`Processes.process_facts` and `Compilation.process_fluxes` hooks, keeping custom topology in the
same validation, canonicalization, and construction pipeline as built-in processes.

#### Formulations

```@docs
Agate.Processes.AbstractFormulation
Agate.Processes.Smith
Agate.Processes.Geider
Agate.Processes.ExponentialSaturation
Agate.Processes.Monod
Agate.Processes.InhibitedMonod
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

### Biogeochemical diagnostics

The [biogeochemical diagnostics example](@ref process_diagnostics_example) uses an
OceanBioME box model to examine production and losses. The same interface accepts
SciML trajectories for calibration.

```julia
using Agate.Diagnostics

npp = biogeochemical_diagnostics(bgc, results, NPP; auxiliary)
grazing = biogeochemical_diagnostics(bgc, results, GrazingLoss; tracer=:P, auxiliary)
specific = biogeochemical_diagnostics(
    bgc, results, GrazingGain; tracer=:Z_1, specific=true, auxiliary
)
budget = biogeochemical_diagnostics(bgc, results, Tendency; tracer=:P_1, auxiliary)
```

Standard diagnostic quantities use the compiled rates and routing weights, with
losses reported as positive magnitudes. They are aggregated by reference biomass
tracer. The following Darwin3 correspondences apply when the model represents the
corresponding physiology and the reference inventory is carbon.

| Selector                                     | Interpretation                                       | Darwin3 diagnostic         |
|:-------------------------------------------- |:---------------------------------------------------- |:-------------------------- |
| `NPP`                                        | Net photosynthetic production before exudation       | `PP`                       |
| `Photosynthesis`                             | Explicit gross photosynthetic fixation               | `PC` (specific)            |
| `Respiration`                                | Explicit respiratory loss                            | `Resp`                     |
| `GrazingLoss`                                | Prey removed by grazing                              | `GR`                       |
| `GrazingGain`                                | Assimilation by grazers                              | `GrGn`, `GrGC` (specific)  |
| `HeterotrophicProduction`                    | Assimilation of non-living substrates                | `HP` (model-dependent)     |
| `MortalityLoss`                              | Mortality of reference biomass                       | `Mort`                     |
| `Exudation`                                  | Growth routed away from reference biomass            | `EXU`                      |
| `Biosynthesis`                               | Growth and consumption retained as reference biomass | `BioSyn` (model-dependent) |
| `Tendency`                                   | Signed contributions to selected tracers             | `gECO` (sum)               |
| `Light`, `Temperature`, `NutrientLimitation` | Compiled growth factors                              | `fIph`, `fTph`, `fnut`     |
| `NutrientResponse`, `QuotaResponse`          | Individual nutrient-response factors                 | `limN`, `limP`, etc.       |

See the [Darwin3 diagnostic definitions](https://darwin3.readthedocs.io/en/latest/phys_pkgs/darwin.html#diagnostics).
Light-driven `Growth` provides the default NPP proxy when respiratory loss is implicit.
For nitrogen models such as Onyx, production is in nitrogen units; carbon comparisons
require an appropriate conversion. A provider can specify explicit fixation and
respiration via `Agate.ModelFamilies.production_processes(family)`, returning named
process coefficients (e.g. `NPP=(fixation=1, respiration=-1)`). Each mapped process
must identify its reference biomass via `:plankton`. Providers own the correspondence
between their physiology and these quantities. Explicit fixation and respiration
are available only with declared mappings.

Select a raw process using its name or type (`Growth`, `Grazing`, `Mortality`,
`Consumption`, `NutrientUptake`, `Remineralization`), or a tuple of them. Raw rates
without a tracer are gross; supplying `tracer` returns signed routed contributions.
A group or PFT selects its realized tracers. `specific=true` normalizes analytically
by the focal biomass; a raw process with ambiguous normalization requires a more
specific selector. Rates retain the existing zero-biomass limits and shared
consumer capacities; undefined singular limits return `NaN`. Limitation factors
are dimensionless and remain separate.

The return value contains `times`, `keys`, and `values` (one tuple per sampled
state, ordered by the keys). Standard rate keys are reference tracer names. Raw
process and factor keys identify individual contributions. Sum only rates with
compatible units; specific rates across classes are not additive community rates.

For SciML, supply the original auxiliary forcing and realized or parameterized
model. For BoxModel, pass a named tuple of `FieldTimeSeries` for all tracers and
any saved auxiliary fields. Missing drivers can be supplied through `auxiliary`.
Saved fields must be single-cell series with matching times. The `times` keyword
selects saved BoxModel times or evaluates a SciML solution at requested times.

```@docs
Agate.Diagnostics.diagnostic_catalogue
Agate.Diagnostics.biogeochemical_diagnostics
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
# u0, tspan and auxiliary specify the box-model experiment.
traits = active_traits(
    family,
    recipe;
    trait_selection=(specificity=(:Z_1,), optimum_predator_prey_ratio=(:Z_1,)),
)
tau = copy(traits.values)
p = realize_trait_parameters(traits, tau)
prob = ode_problem(
    traits.bgc, u0, tspan; p, active_parameters=traits.active_parameters, auxiliary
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

Custom process implementations attach setup-validated semantic facts with
`Processes.process_facts` and lower a `CanonicalProcess` with
`Compilation.process_fluxes` using the shared `CompileContext`. Parameterized custom processes
obtain process-owned operands through `Compilation.process_parameter_operands`. Custom factors
declare ordered inputs with `Processes.factor_inputs`, optional child factors and parameter slots,
and evaluate that semantic operand order through `Processes.factor_value`;
`Processes.factor_applicable` may restrict which processes accept the factor. Extension hooks are
called through their fully-qualified module names. `FluxSpec(target, rate, weight, participants)`
adds optional named participant identities to diagnostics. Fluxes with the same rate object and
participants within a process share a gross rate. Extend `specific_rate_roles` and
`process_specific_rate` for custom analytic rates implemented through `RateOp`.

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
Agate.Compilation.process_fluxes
Agate.Compilation.process_parameter_operands
Agate.Processes.specific_rate_roles
Agate.Processes.process_specific_rate
```

## Named families, recipes, and replay

Named model families support recipe replay around the same definition-driven process compiler. `ModelRecipe` is the `agate.model_recipe.v0.3` family/realization document: it records the family label, canonical plankton/size realization, process parameter overrides, model-setting overrides, sinking choices, and bottom state. Named scientific mappings are canonicalized for recipe equality and content hashing. The selected model provider supplies the canonical component/process definition and setting defaults on replay; the Julia environment identifies the exact implementation. `ModelManifest` records the resolved execution state, including fully resolved model settings.

External family packages subtype `AbstractModelFamily`, provide `default_components`, `default_processes`, and `parameter_definitions`, and identify their recipes with `family_id`. Family-level scientific properties that are not inputs to an individual process equation are declared separately with `setting_definitions` and `ModelSetting`; examples include elemental or diagnostic ratios used by an integration layer. User-facing constructors translate family-specific keywords into `plankton_pfts`, process `parameter_overrides`, and optional `setting_overrides`, then call `Construction.construct(family; ...)`. `normalize_pft_size_structure` resolves the named-family `(n=0,)` shorthand before size validation. Recipes are captured with `capture_model_recipe`, the durable schema identifier is available through `recipe_schema`, and replay explicitly selects the provider through `construct(family, recipe)` or `construct_plus_manifest(family, recipe)`. `import_recipe(path)` reads a recipe configuration for replay with the selected family.

```@docs
Agate.ModelFamilies.ModelSetting
Agate.ModelFamilies.setting_definitions
Agate.Construction.ModelRecipe
Agate.Construction.ModelManifest
Agate.Construction.construct_plus_manifest
Agate.Construction.capture_model_recipe
Agate.Construction.recipe_schema
Agate.Construction.normalize_pft_size_structure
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
Agate.Introspection.auxiliary_field_names
Agate.Introspection.parameter_names
Agate.Introspection.parameter_domains
Agate.Introspection.pfts
Agate.Introspection.plankton_tracers
Agate.Introspection.plankton_diameters
Agate.Introspection.nonplankton_tracers
Agate.Introspection.tracer_groups
Agate.Introspection.interaction_matrix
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
