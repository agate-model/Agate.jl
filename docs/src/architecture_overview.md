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
 3. **Parameter planning** (`Processes/`, `Construction/`). `ParameterPlan`
    combines each model parameter’s requirements to determine its axes, storage layout and
    validation domain. Construction resolves numerical defaults and overrides
    using this plan.
 4. **Rate and flux compilation** (`Compilation/`). A `RateSpec` associates
    each biological rate with signed contributions to its destination tracers.
    Tracer, driver and parameter references become indexed numerical operands;
    the compiled flux terms form one equation per tracer.
 5. **Runtime and inspection** (`Runtime/`, `Diagnostics/`, `Introspection.jl`).
    The compiled equations evaluate biological tendencies. Diagnostics reuse
    compiled rates and retained host-side metadata. Numerical kernels use the
    indices and values needed at runtime. The configured model retains its realised
    construction inputs, allometric laws and live derivations for `active_parameters`.
    Parameterised models and ODE right-hand sides retain diagnostic metadata; device
    adaptation supplies only numerical kernel data.

Named model families and direct `ModelDefinition` construction use this same
path. Recipes record the configuration needed to reconstruct a model family;
the Julia environment determines its implementation.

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

## From biological rates to tracer tendencies

Consider a mortality process transferring nitrogen from a plankton tracer
`P_1` to a detrital pool `D`. With linear mortality coefficient `m`, the
positive loss rate is `r = m P_1`. The process routes that rate with opposite
signs:

```math
\frac{\mathrm{d}P_1}{\mathrm{d}t} = -mP_1, \qquad
\frac{\mathrm{d}D}{\mathrm{d}t} = +mP_1.
```

The two fluxes sum to zero, preserving the represented nitrogen inventory.
Compilation separates three operations:

 1. `RateOp` reads indexed inputs and parameter values, calls the formulation's
    `process_rate` method and evaluates any multiplicative factors.
 2. `FluxTerm` combines that rate with a signed, potentially parameter-dependent
    routing weight.
 3. `StaticFluxEquation` sums the flux terms contributing to a tracer.

A `RateSpec` retains each realized rate's participants and routes during model
construction. That information also supports process-level introspection and
diagnostics, while the runtime equations contain the compact numerical terms.
This is how prognostic tendencies and diagnostic rates share the same scientific
calculations. The [custom light-response example](@ref custom_photoinhibition_example)
shows how a user-defined formulation is evaluated through the `Light` factor
in an existing growth process.

### Optional plankton types and driver layout

The realized plankton functional types determine which processes have active
rates. When removing a PFT also removes its last use of an environmental
driver, construction re-lowers the remaining rates against the reduced input
layout. Otherwise, the first compiled rates are reused. The resulting
`InputOp` indices always refer to the final tracer and auxiliary-field order.

### Using Agate in your own model

Agate calculates biological changes in tracer concentrations from processes
such as plankton growth, grazing and mortality. You can use these calculations
to build your own model: simulate a well-mixed water parcel, add them to a
spatial ocean model, or combine Agate's plankton with nutrient and detritus
processes from another biogeochemical model. The surrounding model advances
tracer concentrations through time and, where relevant, transports them
through space.

| Example                        | Agate calculates                                        | The rest of your model supplies                                                                                  |
|:------------------------------ |:------------------------------------------------------- |:---------------------------------------------------------------------------------------------------------------- |
| Onyx in a SciML box model      | Biological changes in tracer concentrations.            | SciML integrates the ODEs with the chosen forcing.                                                               |
| Agate with Oceananigans        | Biological tracer tendencies and sinking properties.    | Oceananigans handles spatial fields, transport and time stepping.                                                |
| FrankenLOBSTER with OceanBioME | Size-structured plankton growth, grazing and mortality. | OceanBioME's LOBSTER provides the nutrient and detritus processes; Oceananigans advances the spatial simulation. |

For example, `FrankenLOBSTER.construct_plankton(; grid)` creates an Agate-based
plankton component. Passing that component as `plankton` to OceanBioME's
`LOBSTER(grid; plankton, ...)` includes its growth, grazing and mortality in
the larger nutrient--plankton--detritus model. The `NPDPlankton` adapter maps
plankton uptake and waste exchanges to the pools owned by OceanBioME, while
Agate continues to calculate the plankton process rates. See the
[Onyx SciML box model](@ref sciml_box_model_example) and
[single-population OceanBioME box model](@ref npd_plankton_example).

### Active parameters and differentiation

An active-parameter selection changes numerical values while retaining the
compiled model structure. The ordinary SciML RHS captures its parameterized
model before stepping; active-parameter evaluation uses the selected values
through `ParameterizedBGC`. Both paths evaluate the same compiled equations.

The [forward-mode box model](@ref forward_mode_ad_box_model_example)
uses ForwardDiff to differentiate net primary production with respect to
the shared phytoplankton growth prefactor. The
[forward-mode column](@ref forward_mode_ad_column_example) and
[reverse-mode column](@ref reverse_mode_ad_column_example) use Reactant to compile
the simulation and its Enzyme derivatives. The column tests compare these
sensitivities against finite differences from fresh CPU simulations.
Such comparisons verify derivatives for the tested objectives and simulation
setups; scientific equations are checked independently against their
intended formulations.

## Scientific definitions and runtime layout

The [scientific model concepts](scientific_model_concepts.md) explain biological
states, conserved elements, PFTs and product routing. During construction,
PFT names and explicit diameters are canonicalized before assigning tracer and
parameter layouts. Scalar pools precede plankton tracers; the size classes and
states of each plankton component follow a deterministic order. The compiler
uses fixed tracer references when evaluating tendencies.

Each requirement declares a domain. The process identifies the applicable participants.
Construction checks parameter domains and coupled constraints, including quota
ordering and product allocations. Active-parameter updates apply the same
checks. Interaction parameters may have dense storage while only declared
consumer-resource edges contribute to rates. Model introspection exposes
parameter domains for inference and diagnostics.

## Extending biological processes

Custom process topologies implement `Processes.process_facts`, which supplies
validated semantic facts, and `Compilation.process_rate_specs`, which lowers a
`CanonicalProcess` through the shared `CompileContext`. Parameterized custom
processes use `Compilation.process_parameter_operands` to obtain static operands.
They participate in the same validation, canonicalization, parameter planning
and compilation pipeline as built-in processes. Formulations and factors can be
extended by declaring their parameter requirements and implementing their numerical methods.

The [custom light-response example](@ref custom_photoinhibition_example) and
[custom temperature-response example](@ref custom_temperature_response_example)
show how to define new formulations and use them through the `Light` and
`Temperature` factors in an existing growth process. The
[extension interfaces](api.md) document the methods for custom factors and
process topologies.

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
