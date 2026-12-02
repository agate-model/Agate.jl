# Architecture

Agate separates scientific model definition from setup-time compilation and runtime execution.

## Model workflow

A process-defined model moves through five stages:

 1. **Definition** (`Components/`, `Processes/`, and `Parameters/`).
    `Plankton` describes prognostic state identity and structural realization, while `Pool` describes one scalar elemental material inventory. A plankton realizes PFTs, each with one or more SizeClasses, and carries one or more aligned prognostic states per realized SizeClass. Named processes describe scientific transformations and bind formulation-local parameter slots directly to stable model-parameter names. The keyed parameter block owns each parameter's default and storage policy.

 2. **Validation, canonicalization, and realization** (`Processes/` and `Components/`).
    Agate validates scientific references and structural compatibility, canonicalizes process identity and factor order, canonicalizes intrinsic or family plankton realization once before layout construction, realizes each PFT into one or more SizeClasses separately from concrete prognostic tracers, discovers process drivers, and resolves process-local participant axes.

 3. **Flux compilation** (`Compilation/`).
    A setup-time compile context carries the canonical definition, realized layout, and parameter plan through lowering. Parameter operands resolve realized entity identity directly against storage labels during setup, so only final static indices enter runtime terms. Participant states and one-tracer-per-entity components are realized through one shared tracer + entity-position traversal, which is reused by one-axis and two-axis process lowering. Growth authoring uses `reference_resource` and element-keyed `additional_resources` to specify material transfer explicitly. Growth may have zero or more multiplicative factors; with none, its rate is simply the maximum-rate scale times biomass. Additional stoichiometric draws are valid only for Elements that the Growth plankton does not already carry as explicit prognostic States. `NutrientLimitation` may therefore mix external `NutrientResponse` and internal `QuotaResponse` subfactors while material transfer remains process-owned. Growth also owns its maximum-rate binding; Smith and Geider light factors consume that resolved process scale rather than declaring a second parameter slot, while light formulations that do not depend on the growth scale use only their own inputs and parameters. Each named process produces generic target + rate + weight flux specifications with realized participant identities. Fluxes are grouped by target tracer and lowered into static compiled equations with no target symbols or process metadata in runtime terms. The same specifications are retained in host metadata for on-demand diagnostic selection; device adaptation discards this metadata.

 4. **Construction and replay** (`Construction/`).
    Direct `ModelDefinition` construction resolves defaults and overrides from the model
    definition. External model packages such as Onyx use the same
    definition-driven core. Recipes record a family label and the canonical realization
    inputs required by the model constructor; replay selects the family explicitly and follows
    the normal construction path. Julia's package environment identifies the implementation.

 5. **Runtime and inspection** (`Runtime/`, `Diagnostics/`, and `Introspection.jl`).
    Runtime kernels evaluate lean compiled terms with resolved tracer and parameter indices. Diagnostics and introspection expose the realized model without reinterpreting the model definition.

The central data flow is:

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

## Biogeochemical diagnostic evaluation

The host-side process metadata retains named rates, participant identities, factors and
routed flux weights. Diagnostic selection resolves process types and tracer groups once,
then builds a local evaluator using the compiled rate operands and flux terms. Standard
scientific quantities combine these terms by reference biomass tracer; the SciML and
OceanBioME box-model adapters supply saved tracer and auxiliary values to the same evaluator.
The prognostic kernels continue to evaluate the static tendency IR.

Model providers with separately represented fixation and respiration can specialize
`Agate.ModelFamilies.production_processes(family)` to identify the gross reference-biomass
rates used in NPP, photosynthesis and respiration. For example:

```julia
(
    NPP=(fixation=1, respiration=-1),
    Photosynthesis=(fixation=1,),
    Respiration=(respiration=1,),
)
```

Each named process must identify a `:plankton` participant and use its reference biomass
units. The provider establishes the scientific correspondence and Agate combines the
compiled terms using the declared signs. See [Biogeochemical diagnostics](@ref biogeochemical_diagnostics_guide)
for interpretation and usage.

## Custom process extension boundary

Custom process implementations that need new flux topology can extend
`Processes.process_facts` to attach setup-validated semantic facts to an `AbstractProcess` and
`Compilation.process_fluxes` to lower the resulting `CanonicalProcess` using the shared
`CompileContext`. Parameterized custom processes use `Compilation.process_parameter_operands`
to receive process-owned static operands without depending on dense binding references. Custom
processes otherwise follow the same model-definition, validation, canonicalization,
parameter-planning, construction, and runtime pipeline as built-in processes. Formulations and
factors use the same method-based slot/input/rate protocol.

## Scientific boundaries

Components describe structure rather than ecological role. A `Plankton` declares prognostic `states` as a NamedTuple mapping each state identity to its conserved Element, using `nothing` for non-elemental states, plus one `reference_state`; for example, `states=(biomass=:carbon, chlorophyll=nothing)`. State identity is therefore independent of Element identity; the current contract permits at most one prognostic state per conserved Element. A plankton realizes one or more PFTs, and every PFT realizes one or more SizeClasses. `variable_states` is the derived set of all states other than the reference state. Each realized SizeClass carries one tracer per prognostic state: a one-state plankton uses identities such as `P_1` and `P_2`, while a multi-state plankton realizes state-qualified tracers such as `P_1_biomass` and `P_1_chlorophyll`. Interaction and plankton parameter axes are realized per parameter from its actual process applicability and therefore do not grow with state multiplicity. Setup resolves authored state identities to internal plankton-state references and compilation lowers those references to concrete static tracer operands, so no state-name lookup enters runtime kernels. `state_element` centrally reads the declared conserved-element bookkeeping identity for each state. Derived quantities such as N:C can then be expressed from prognostic state operands.

`plankton_pfts` maps each logical Plankton directly to its named PFT size specifications. PFT mapping order is canonicalized by identity before layout realization, so authored key order does not change tracer, parameter, interaction, or manifest order. Explicit diameter vectors are likewise canonicalized by ascending diameter before SizeClass identities are assigned. Physical layout uses a structural component order: all scalar Pool tracers are realized first, followed by Plankton in component order and each Plankton's canonical PFT/SizeClass order.

A PFT is defined by its functional parameter identity, not by size. Every PFT realizes at least one SizeClass. Without an explicit size structure it realizes one implicit singleton SizeClass named by the PFT, with no diameter metadata; an explicit size structure realizes one or more `<pft>_<index>` SizeClasses with physical diameters. `n=0` is only a high-level named-model constructor shorthand for that implicit singleton and is normalized to `nothing` before core realization; `n=1` denotes one explicit SizeClass with a real diameter.

A mixotroph is an ordinary plankton participating in both growth and living-prey consumption. `Consumption` is the single consumer-resource process for living prey, bacterivory, mixotrophy, and material-pool consumption. `PreferentialGrazing` interprets `maximum_rate` as one consumer-level ingestion capacity shared across all declared living prey, while `HeterotrophicConsumption` shares one consumer-level uptake capacity across substitutable substrates, with consumer-resource `half_saturation` and `substrate_preference` controlling affinity and accessibility. Process products are expressed directly through `products=` or `unassimilated_products=`. `Products` provides conservative named allocation when one process flux has multiple destinations. Collection-valued participant roles use plural keywords such as `plankton=`, `consumers=`, `resources=`, and `sources=`; each accepts either one `Symbol` or a tuple and is canonicalized to a tuple during authoring. Remineralization maps many `sources=` to one `destination=`. Bacterioplankton may consume organic-matter pools and be consumed as living prey through the same consumer-resource machinery. Pools are scalar material inventories; size/PFT realization is owned by `Plankton`.

Named factors are multiplicative within a process, while independent named processes add through their fluxes to a tracer equation. Growth bookkeeping is validated per Element: an Element represented by an explicit prognostic plankton State is updated by an explicit state-changing process such as `NutrientUptake` and cannot also be supplied implicitly through Growth resources, while implicit Elements are declared once through `Plankton.composition`. `NutrientLimitation.responses` is keyed by Element identity, independently of whether each response reads an external Pool or an internal quota State. Built-in Growth and `NutrientUptake` do not synthesize arbitrary non-elemental prognostic states; model families that require such synthesis can currently provide it through the custom-process extension boundary. Products and component composition map process rates into affected material and element pools. Multi-destination `Products` authors exactly N-1 fractions; the omitted destination receives `1 - sum(fractions)`, so routing closes conservatively without a redundant parameter. A product may target one pool directly, derive several elemental products from a component's implicit composition, or route the actual elemental inventories of a multi-state plankton through an element-to-pool mapping. Multi-state mortality and living-prey consumption use the reference state to define the shared specific loss intensity, apply that intensity to every prognostic state, and route both prognostic and implicit elemental inventories into products. Non-elemental states such as chlorophyll are removed proportionally without creating a second elemental inventory. When one mortality or living-prey consumption process routes products from multiple source plankton, its destinations cover the union of their represented Elements; each source contributes only the Elements it carries. Living-prey consumers may use implicit composition when realized elemental ratios match every prey; the corresponding elements follow assimilation into the consumer reference state. Material-pool consumers use explicit elemental inventories.

Parameter slots are resolved once during canonicalization and own their scientific numeric domain (`finite`, nonnegative, positive, or `[0,1]`). Shared parameter identity requires compatible semantic axes and domains. Construction validates fully realized storage against those domains plus coupled formulation constraints such as quota ordering and product budgets; the same coupled constraints are rechecked when active parameter vectors create a runtime wrapper or box ODE problem. `parameter_domains` exposes slot domains for inference workflows. Rank-2 parameters may use dense rectangular storage while binding-derived applicability records only the modeled interaction edges; introspection exposes those edges and active selection rejects unused Cartesian cells. Each canonical process carries dense references into the single ordered `ParameterBinding` tuple, arranged to mirror its process, factor, and product structure. Lowering consumes those references directly; scientific tree paths remain setup-time validation/error context rather than a second lookup key representation.

## Source tree

```text
src/
|-- Components/         # component authoring, diameter specs, realized topology
|-- Processes/             # authoring, canonicalization, parameter planning, authored validation, parameter validation
|-- Compilation/           # runtime IR, process flux lowering, static compilation
|-- ModelFamilies/         # model-family interface and settings
|-- Parameters/            # parameter definitions, defaults, derivations, and storage policy
|-- Construction/          # parameter realization, construction, recipes, manifests, replay
|-- Library/               # scientific kernels, forcings, and allometric utilities
|-- Runtime/               # active parameters and box-ODE utilities
|-- Diagnostics/           # model checks and diagnostics
|-- Integrations/          # OceanBioME NPD integration
`-- Introspection.jl       # model inspection utilities

examples/                  # runnable examples
test/                      # behavior and integration tests
```
