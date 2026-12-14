# [Scientific model concepts](@id scientific_model_concepts_guide)

The [Defining models](@ref defining_models_guide) guide shows a small, complete
model. This page explains the scientific choices needed when defining more
complex ecosystems.

## Components, states, and conserved elements

A `Pool` represents one nonliving material inventory, such as dissolved
nitrogen. A `Plankton` represents living organisms with one or more prognostic
*states*. A state name identifies what is tracked; its associated *element*
identifies the conserved material in that inventory.

For example:

```julia
using Agate.Components: Plankton, Pool

nutrient = Pool(:nitrogen)
phyto = Plankton(;
    states=(biomass=:carbon, chlorophyll=nothing),
    reference_state=:biomass,
    size_structure=[1.0, 2.0],
)
```

Here, `biomass` is a carbon inventory, while `chlorophyll` is a non-elemental
state. `reference_state` specifies the state used as the basis for rates and
losses. Each conserved element can be represented by at most one prognostic
state within a plankton component. Different states are tracked separately;
for example, the `phyto` component above has `phyto_1_biomass` and
`phyto_1_chlorophyll` tracers for its first size class (the actual tracer prefix
comes from the component name in `ModelDefinition`).

A plankton can alternatively represent an element through an implicit
`composition` ratio instead of a prognostic state for that element. This is
useful when, for example, nitrogen follows a fixed ratio to a carbon reference
state. See [`Plankton`](api.md) for the declaration and conservation rules.

### PFTs and size classes

Trait-based modelling represents ecological differences through properties such
as resource use, temperature response, and cell size
[LitchmanKlausmeier2008, FollowsDutkiewicz2011](@cite). Size-dependent growth
and grazing can shape plankton food webs [Ward2012](@cite), while models with
many plankton types can explore diversity across size, biogeochemical function,
and thermal tolerance [Dutkiewicz2020](@cite).

A plankton component can contain named plankton functional types (PFTs), each
with one or more size classes. **A PFT is a scientific identity; a size class
specifies its diameter.** Diameters are positive equivalent spherical diameters
(ESD). A model may define explicit diameters on `Plankton`, or a model family
may supply named PFT defaults and allow overrides during construction.

For example, a model family might define two phytoplankton PFTs, `small` and
`large`, with different size classes:

```julia
plankton_pfts = (P=(small=[2.0, 4.0], large=[10.0]),)
```

A component whose `size_structure` is omitted has *unspecified* sizes until
construction supplies them. In a family with named defaults, omitted PFTs
inherit those defaults, while `0` explicitly removes a PFT or group. The
[Size structure example](@ref size_structure_example) shows the complete syntax
and an executable model-user example.

## Processes, factors, and interactions

Processes describe transformations of matter. For instance, `Growth` transfers
material into plankton, `Consumption` transfers material from prey or organic
pools, and `Mortality` removes biomass. A mixotroph is simply a `Plankton`
that participates in both `Growth` and `Consumption`; the component itself
need not be a special mixotroph type.

*Factors* modify a process's rate without introducing a second transfer.
For instance, `Light(Smith(); driver=:PAR)` reduces growth in low light, and
`NutrientResponse(Monod(); resource=:N)` reduces it at low nutrient
concentration. Factors within a process multiply its rate, while distinct
processes contribute their own fluxes to each affected tracer.

`Growth` takes material for its reference state from the pool identified by
`reference_resource`. Additional implicitly represented elements can be supplied
through `additional_resources`. When a plankton already tracks an element as a
separate prognostic state, its uptake is represented by a separate state-changing
process such as `NutrientUptake`. Multi-nutrient `NutrientLimitation` responses
are keyed by conserved element, whether they read an external pool or an
internal quota. The [mixotrophy](@ref mixotrophy) and
[bacterioplankton](@ref detritus_bacteria) examples show living and nonliving
resources in practice.

## Where does the material go?

Processes specify the destination of any material they release. A single
destination can be given directly, such as
`unassimilated_products=:N` in the mixotrophy example.

For multiple destinations, `Products` assigns named fractions. For example,
if growth releases some nitrogen, that released material can be divided
between dissolved organic matter (`DOM`) and ammonium (`NH4`):

```julia
using Agate.Processes: Products

products = Products(
    (dissolved=:DOM, inorganic=:NH4); fractions=(inorganic=:inorganic_share,)
)
```

The model must also define pools `DOM` and `NH4` and the parameter
`inorganic_share`. The fraction sent to `DOM` is the remainder,
`1 - inorganic_share`. For **N destinations, specify N − 1 fractions** so
all released material is accounted for.

`PreferentialGrazing` treats `maximum_rate` as a shared consumer-level
capacity across living prey; `HeterotrophicConsumption` similarly shares uptake
capacity across substitutable nonliving substrates. The
[mixotrophy](@ref mixotrophy) and [bacterioplankton](@ref detritus_bacteria)
examples illustrate those different resource types.

For multi-state plankton, mortality and grazing apply a shared specific loss
intensity to each prognostic state. Elemental inventories are routed to their
corresponding products; non-elemental states such as chlorophyll can be removed
without creating a second elemental inventory. Implicit elemental ratios must
remain compatible with assimilation into living consumers. These constraints
are validated during construction. Current built-in growth and uptake processes
update declared elemental inventories; synthesizing other prognostic states
requires an explicitly defined process.

## Parameters and settings

A formulation declares its parameter requirements. For example, a growth
formulation needs `maximum_rate`. The process can connect that requirement
to a model parameter using `bindings=(maximum_rate=:growth_rate,)`.
The model defines `growth_rate` and its default in `parameter_definitions`.
Agate determines the storage layout from the participating organisms and interactions.

`ConstructionParameter` and `DerivedDefault` support parameters calculated
from other values during construction, such as size-dependent predator–prey
interaction matrices. Model authors can implement simple numerical derivations
or prepare structural information for repeated evaluation. The
[Derived interaction parameters](@ref derived_interaction_parameters_example)
example demonstrates a custom derivation, its realized interaction matrix, and
its effect on a simulated food web.

`ModelSetting` describes a model-family property that affects the constructed
model but is not a parameter of an individual process, such as a
carbon-to-nitrogen conversion ratio.

The [API reference](api.md) documents numerical parameter domains and
advanced authoring methods. Compiler representation and parameter planning
are covered in [Architecture](architecture_overview.md).

## Packaging a named model family

A model family supplies a reusable scientific definition behind a constructor,
so model users can change parameters and PFT sizes without writing their own
`ModelDefinition`. The public family hooks describe the model:

| Interface               | Purpose                                         |
|:----------------------- |:----------------------------------------------- |
| `component_definitions` | Define the scientific components                |
| `process_definitions`   | Define the biological processes                 |
| `parameter_definitions` | Supply named parameters and defaults            |
| `default_plankton_pfts` | Optionally name PFTs and their default sizes    |
| `plankton_roles`        | Map user-facing roles to component names        |
| `setting_definitions`   | Supply optional model-level scientific settings |
| `select_variant`        | Optionally select a named scientific variant    |

For example, an external model package may provide
`default_plankton_pfts(::MyFamily)` returning
`(P=(small=[2.0], large=[10.0]),)`. A constructor can then accept a partial
override such as `(P=(small=[4.0],),)`, retaining `large` at its default size.
The model's identity is registered through `family_id`; the construction and
recipe interfaces manage resolution and reproducible replay.

See [Named families and recipes](api.md) for method signatures and
[Saving and replaying configurations](@ref export_model_recipe) for the user
workflow.
