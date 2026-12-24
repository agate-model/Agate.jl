# [Defining models](@id defining_models_guide)

To build a new ecosystem model with Agate, describe **what is present** (plankton
and material pools), **what happens** (biological processes), and **the values
that control how processes behave** (parameters). Agate assembles these
descriptions into a model that can be simulated.

If you want to change the parameters or plankton sizes of an existing model,
start with [Configuring existing models](@ref configuring_models_guide) instead.

## Main building blocks

### Components — what exists in the model

| Constructor     | Description                                            |
|:--------------- |:------------------------------------------------------ |
| `Pool(...)`     | Nonliving material, such as nutrients or detritus.     |
| `Plankton(...)` | Living organisms with defined states and size classes. |

### Processes — what happens

| Constructor        | Description                                                  |
|:------------------ |:------------------------------------------------------------ |
| `Growth(...)`      | Biomass production and associated resource uptake.           |
| `Consumption(...)` | Consumption of living organisms or nonliving organic matter. |
| `Mortality(...)`   | Loss of living plankton biomass.                             |

### Factors — what influences processes

| Constructor             | Description                                  |
|:----------------------- |:-------------------------------------------- |
| `NutrientResponse(...)` | How nutrient availability affects a process. |
| `Light(...)`            | How light availability affects a process.    |
| `Temperature(...)`      | How temperature affects a process.           |

**`Parameter(...)`** defines numerical values controlling model behaviour,
such as growth rates, nutrient affinities, and efficiencies.

**`ModelDefinition(...)`** brings components, processes, and parameters together
into a scientific model definition.

The [scientific model concepts](scientific_model_concepts.md) explain these
building blocks in more detail.

## A small model: nutrients and phytoplankton

In this example, one phytoplankton size class (`P_1`) grows by taking up nitrogen
from a nutrient pool (`N`). Its growth rate increases with nutrient availability
according to a Monod response.

```@example defining_models_first
using Agate.Components: Plankton, Pool
using Agate.Processes: Growth, ModelDefinition, Monod, NutrientResponse
using Agate.Parameters: Parameter
using Agate.Construction: construct
using Agate.Introspection: tracer_names
using Oceananigans.Units: day

components = (;
    N=Pool(:nitrogen),
    P=Plankton(;
        states=(; nitrogen=:nitrogen), reference_state=:nitrogen, size_structure=[1.0]
    ),
)

processes = (;
    growth=Growth(;
        plankton=:P,
        reference_resource=:N,
        bindings=(; maximum_rate=:growth_rate),
        factors=(;
            nutrients=NutrientResponse(
                Monod(); resource=:N, bindings=(; half_saturation=:half_saturation)
            ),
        ),
    ),
)

parameter_definitions = (; growth_rate=Parameter(0.5 / day), half_saturation=Parameter(0.2))

model = construct(ModelDefinition(; components, processes, parameter_definitions))
tracer_names(model)
```

The three named blocks have different jobs:

  - `components` defines `N` as a nutrient pool and `P` as living plankton.
  - `processes` defines nitrogen transfer from `N` into `P`, with a nutrient
    response that modifies the growth rate.
  - `parameter_definitions` gives each model parameter a default. The growth
    process binds its `maximum_rate` requirement to `growth_rate`. The Monod
    response uses the model parameter `half_saturation` of the same name.

`construct` produces the compiled model. The
[seasonal bloom example](@ref npd_plankton_example) adds light and mortality
to this growth model and couples it to OceanBioME's LOBSTER. To integrate
a complete ecosystem with SciML, see [Onyx in a SciML box model](@ref sciml_box_model_example).

## Setting defaults by plankton functional type

Use [`ByPFT`](@ref Agate.Parameters.ByPFT) to give all size classes of a plankton
functional type (PFT) the same starting value. Here we extend the growth model
with two diatom classes and a picoplankton class. Their maximum growth rates
are 0.8, 0.8 and 0.5 per day, respectively.

```@example defining_models_first
using Agate.Parameters: ByPFT

rates = Parameter(ByPFT(0.5 / day; Diatom=0.8 / day))
parameters = (; parameter_definitions..., growth_rate=rates)
definition = ModelDefinition(; components, processes, parameter_definitions=parameters)
plankton_pfts = (P=(Diatom=[5.0, 10.0], Pico=[1.0]),)
model = construct(definition; plankton_pfts)
model.parameters.growth_rate .* day
```

A named override can target a PFT or a single class. A class takes precedence
over its PFT in either order. Here the diatom rates become 0.6 and 0.9 per day.

```@example defining_models_first
overrides = (growth_rate=(Diatom_2=0.9 / day, Diatom=0.6 / day),)
updated = construct(definition; plankton_pfts, parameter_overrides=overrides)
updated.parameters.growth_rate .* day
```

This works for vector `Parameter` and `ConstructionParameter` inputs with direct
defaults. Explicit values also stay fixed when fitting an allometric law.
Names refer to the realized PFTs on the parameter's axis. A scalar override
sets the entire vector.

Identical defaults leave classes independently selectable. To fit one value
for both diatoms in the original model, use [`Shared`](@ref Agate.Runtime.Shared).

```@example defining_models_first
using Agate.Runtime: Shared, active_parameters, realize_parameters

active = active_parameters(model; growth_rate=Shared(:Diatom))
realize_parameters(active, [0.7 / day]) .* day
```

Use `Parameter(law)` for a single allometric law or
`ConstructionParameter(law; axes=:resource)` for a size-dependent resource trait.
To apply a law to one PFT, pass it as a group default or override. Here one
prefactor controls both diatom rates through their cell volumes. The pico rate
stays fixed.

```@example defining_models_first
using Agate.Library.Allometry: AllometricParam, PowerLaw

law = AllometricParam(PowerLaw(); prefactor=2 / day, exponent=-0.15)
overrides = (growth_rate=(Diatom=law,),)
scaled = construct(definition; plankton_pfts, parameter_overrides=overrides)
active = active_parameters(scaled; growth_rate=(Diatom=(prefactor=true,),))
realize_parameters(active, [1.8 / day]) .* day
```

Choose [`ByComponent`](@ref Agate.Parameters.ByComponent) when a trait belongs
to the biological component across PFT changes. For example,
`Parameter(ByComponent(0.5 / day; P=law))` applies the law to every PFT in
`P`. Group names in overrides, coefficient selections and `Shared` then refer
to components. An unqualified coefficient such as `growth_rate=(prefactor=true,)`
always selects the fallback law.

## Adding biological interactions

A plankton component does not have a fixed ecological role: the processes it
participates in determine its behaviour. For example, a mixotroph can grow from
nutrients and consume other plankton. The [mixotrophy example](@ref mixotrophy)
shows both processes in one model definition.

The [bacterioplankton example](@ref detritus_bacteria) adds consumption of
nonliving organic matter, grazing of bacteria by zooplankton, and a temperature
factor. These examples include their complete definitions and can be run as
standalone Julia scripts.

## Deriving interaction parameters

Some process parameters depend on biological traits rather than being supplied
individually. `ConstructionParameter` defines an input to a derivation, while
`DerivedDefault` calculates the corresponding process parameter. For
size-dependent matrices, `prepare_default` can calculate the fixed predator and
prey mappings once, leaving a numerical function to evaluate as traits change.

The [Derived interaction parameters](@ref derived_interaction_parameters_example)
example implements a size-selective predator–prey preference, visualizes its
realized matrices, and compares two closed food-web simulations. It also shows
how construction traits can update the matrix without rebuilding the model.

## Choosing scientific formulations

A *formulation* specifies how a process or factor responds to its inputs. In the
first example, `Monod()` makes growth saturate with nutrient concentration.
For a model with separate nitrate (`NO3`) and ammonium (`NH4`) pools, a model
author could instead describe ammonium inhibition of nitrate limitation:

```julia
using Agate.Processes: NutrientResponse, Parker1993

nitrate_response = NutrientResponse(
    Parker1993();
    resource=:NO3,
    inhibitor=:NH4,
    bindings=(;
        half_saturation=:nitrate_half_saturation,
        inhibitor_half_saturation=:ammonium_inhibition_scale,
    ),
)
```

This example defines a **factor** to use inside a growth process; it does not
by itself transfer nutrients. The model must also define the named pools and
parameters. See the [scientific formulation library](library.md) for the
available responses.

### Implementing custom formulations

New light and temperature responses can be defined with an
`AbstractFormulation`, its `parameter_requirements`, and a numerical `factor_value`
method. Pass the formulation to `Light(...; driver=:PAR, bindings=(; ...))` or
`Temperature(...; bindings=(; ...))` to use it in a process. `Light` supplies the
named irradiance driver; `Temperature` reads `:temperature` by default and can
instead read a scalar model component. Formulation requirements specify the parameter
axes and numerical domains; `parameter_order_constraints` can enforce ordered
physiological limits.

For factors requiring additional environmental inputs, prognostic states, or
nested responses, authors can define an `AbstractFactor` with `factor_inputs`
and `factor_subfactors`. An input such as `FactorProcessRequirement(:maximum_rate)`
reads the enclosing Growth process's rate scale through its authored binding.
The corresponding `factor_value` method receives operands in the declared
order, followed by nested responses and factor-owned parameter requirements.

These standalone examples use the `Light` and `Temperature` wrappers, construct
a nutrient-phytoplankton model, and simulate environmental responses:

  - [Implementing a custom light response](@ref custom_photoinhibition_example)
    adds photoinhibition and compares three irradiance treatments.
  - [Implementing a custom temperature response](@ref custom_temperature_response_example)
    adds a peaked thermal response, enforces ordered temperature limits and
    compares four temperature treatments.

Each example includes its complete Julia implementation and the resulting
simulation figure. The [API reference](api.md) documents the factor and
formulation extension methods.

## States, products, and model families

The [scientific model concepts](scientific_model_concepts.md) explain how Agate
tracks conserved elements, multiple plankton states, PFTs, and the destinations
of material released by a process.

When sharing a model as a Julia package, a model author can define an
`AbstractModelFamily` with reusable default components, processes, and
parameters. Optional family hooks provide default PFTs, settings, and named
variants. These are documented in the
[model-family API](api.md); the [Onyx](@ref Onyx) and
[FrankenLOBSTER.jl](@ref FrankenLOBSTER) packages illustrate the resulting
constructor-based experience for model users.
