# Architecture

Agate separates scientific model definitions, model construction and biological
rate evaluation. Its compiled equations can be used with SciML, Oceananigans or
OceanBioME. For the scientific authoring interface, see
[Defining models](@ref defining_models_guide).

## Compilation and runtime

A model passes through five stages during construction and simulation.

 1. **Scientific definition** (`Components/`, `Processes/`, `Parameters/`).
    `Plankton` declares living states and size classes; `Pool` declares scalar
    material inventories. Processes link participants, formulations and named
    parameters. Parameter definitions supply defaults and storage rules.
 2. **Validation and realization** (`Processes/`, `Components/`).
    Agate checks scientific references and structural compatibility, establishes
    canonical process identities, and realizes plankton functional types (PFTs)
    and their SizeClasses. It then determines tracer layout, process participants
    and required environmental drivers.
 3. **Flux compilation** (`Compilation/`). Each biological rate and its
    contributions to tracers are represented by a `RateSpec`. For example,
    grazing can remove prey biomass, retain part in the consumer and route the
    remainder to a material pool. Rates are collected into tracer tendencies;
    tracer and parameter names are resolved to indices at construction time.
 4. **Construction and replay** (`Construction/`). Parameter defaults and
    overrides are realized independently of flux compilation. Direct
    `ModelDefinition` construction and named model-family constructors share
    the same scientific compilation path. Recipes record the inputs needed to
    select and reconstruct a family configuration; the Julia environment
    identifies the implementation.
 5. **Runtime and inspection** (`Runtime/`, `Diagnostics/`, `Introspection.jl`).
    Compiled numerical terms evaluate biological tendencies. Diagnostics and
    introspection use the realized model and retained host-side rate metadata.
    Device kernels evaluate only the numerical terms needed at runtime.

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

`ParameterPlan` defines named parameter axes and storage without requiring
materialized parameter values. `CompileContext` uses that plan, canonical
process bindings and the realized layout to compile rates. Both branches meet
when the runtime is assembled. Runtime indices implement the named tracer and
parameter structure without repeated lookups.

## Scientific definitions and runtime layout

The [scientific model concepts](scientific_model_concepts.md) explain biological
states, conserved elements, PFTs and product routing. During construction,
PFT names and explicit diameters are canonicalized before assigning tracer and
parameter layouts. Scalar pools precede plankton tracers; the size classes and
states of each plankton component follow a deterministic order. The compiler
uses fixed tracer references when evaluating tendencies.

Each process declares parameter-slot domains and applicable participants.
Construction checks parameter domains and coupled constraints, including quota
ordering and product allocations. Active-parameter updates apply the same
checks. Interaction parameters may have dense storage while only declared
consumer-resource edges contribute to rates. Model introspection exposes
parameter domains for inference and diagnostics.

## Extending biological processes

Custom process topologies implement `Processes.process_facts`, which supplies
validated semantic facts, and `Compilation.process_rates`, which lowers a
`CanonicalProcess` through the shared `CompileContext`. Parameterized custom
processes use `Compilation.process_parameter_operands` to obtain static operands.
They participate in the same validation, canonicalization, parameter planning
and compilation pipeline as built-in processes. Formulations and factors can be
extended through the corresponding method-based slot and evaluation protocols.

See the [extension interfaces](api.md) for method documentation and
[scientific model concepts](scientific_model_concepts.md) for authoring examples.

## Biogeochemical diagnostics

Diagnostics select and combine the compiled biological rates also used by
prognostic equations. SciML and Oceananigans control numerical integration,
sampling and output. New diagnostic quantities can extend
[`diagnostic_terms`](@ref Agate.Diagnostics.diagnostic_terms).
See [Biogeochemical diagnostics](@ref biogeochemical_diagnostics_guide) for
scientific definitions and examples.

## Source tree

```text
src/
|-- Components/       # model components, diameters and realized topology
|-- Processes/        # processes, canonicalization and parameter planning
|-- Compilation/      # process lowering and compiled numerical terms
|-- ModelFamilies/    # reusable family interfaces and model settings
|-- Parameters/       # definitions, defaults and parameter derivations
|-- Construction/     # model assembly, recipes and replay
|-- Library/          # scientific formulations and numerical kernels
|-- Runtime/          # ODE utilities and active parameters
|-- Diagnostics/      # diagnostics and scientific outputs
|-- Integrations/     # OceanBioME NPD adapter
`-- Introspection.jl  # model inspection

examples/              # standalone scientific examples
test/                 # CPU, AD and integration tests
```
