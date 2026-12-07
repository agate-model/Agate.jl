# Architecture

Agate separates scientific model definition from setup-time compilation and runtime execution.

## Model workflow

A process-defined model moves through five stages:

 1. **Definition** (`Components/`, `Processes/`, and `Parameters/`).
    `Plankton` describes prognostic state identity and structural realization, while `Pool` describes one scalar elemental material inventory. A plankton realizes PFTs, each with one or more SizeClasses, and carries one or more aligned prognostic states per realized SizeClass. Named processes describe scientific transformations and bind formulation-local parameter slots directly to stable model-parameter names. The keyed parameter block owns each parameter's default and storage policy.

 2. **Validation, canonicalization, and realization** (`Processes/` and `Components/`).
    Agate validates scientific references and structural compatibility, canonicalizes process identity and factor order, canonicalizes intrinsic or family plankton realization once before layout construction, realizes each PFT into one or more SizeClasses separately from concrete prognostic tracers, discovers process drivers, and resolves process-local participant axes.

 3. **Flux compilation** (`Compilation/`).
    The compiler represents each biological rate and its tracer contributions as a
    `RateSpec`. For example, a grazing rate removes prey biomass, adds assimilated
    biomass to the consumer and routes the remainder to other pools. Contributions
    are grouped by tracer to build the prognostic equations. Tracer and parameter
    references are resolved to static indices during setup. The rate-and-route
    records remain available on the host for diagnostics and introspection;
    device kernels use only the compiled numerical terms.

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

## Biogeochemical diagnostic evaluation

Diagnostics select and combine the compiled biological rates used in the prognostic
model. SciML and Oceananigans control integration, sampling and output. Contributors
can define new quantities by extending [`diagnostic_terms`](@ref Agate.Diagnostics.diagnostic_terms).
See [Biogeochemical diagnostics](@ref biogeochemical_diagnostics_guide) for examples.

## Custom process extension boundary

Custom process implementations that need new flux topology can extend
`Processes.process_facts` to attach setup-validated semantic facts to an `AbstractProcess` and
`Compilation.process_rates` to lower the resulting `CanonicalProcess` using the shared
`CompileContext`. Parameterized custom processes use `Compilation.process_parameter_operands`
to receive process-owned static operands without depending on dense binding references. Custom
processes otherwise follow the same model-definition, validation, canonicalization,
parameter-planning, construction, and runtime pipeline as built-in processes. Formulations and
factors use the same method-based slot/input/rate protocol.

## Scientific authoring and compiler boundaries

The [Defining models](@ref defining_models_guide) guide and
[scientific model concepts](scientific_model_concepts.md) explain biological
states, PFTs, factor responses and conservative product routing. Those are
scientific declarations made by model authors.

During realization, PFT names and explicit diameters are canonicalized before
tracer and parameter layouts are assigned. Scalar pools are laid out before
plankton tracers; each plankton's size classes and states follow a deterministic
order. The compiler replaces authored state names with fixed tracer references
for runtime evaluation.

Each process defines its parameter-slot domains and applicable participants.
Construction validates resolved parameters and coupled constraints, including
quota ordering and product allocations; active-parameter updates recheck the
same constraints. Interaction parameters can use dense storage while only
modeled consumer-resource edges are active. `parameter_domains` and
introspection expose those scientific constraints for inference, while the
`ParameterPlan` and compiler use indices rather than repeated name lookups.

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
