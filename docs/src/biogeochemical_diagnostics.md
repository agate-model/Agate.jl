# [Biogeochemical diagnostics](@id biogeochemical_diagnostics_guide)

Agate evaluates selected biological rates and environmental factors from the same
compiled expressions as the prognostic model. The [Onyx box model example](@ref process_diagnostics_example)
shows how to record and plot tracer concentrations, production and losses during a simulation.

## Diagnostic quantities

| Selector                                     | Interpretation                                       |
|:-------------------------------------------- |:---------------------------------------------------- |
| `NPP`                                        | Net photosynthetic production before product routing |
| `Photosynthesis`                             | Gross photosynthetic fixation                        |
| `Respiration`                                | Respiratory loss                                     |
| `GrazingLoss`                                | Prey removed by grazing                              |
| `GrazingGain`                                | Assimilation by grazers                              |
| `HeterotrophicProduction`                    | Assimilation of non-living substrates                |
| `MortalityLoss`                              | Mortality of reference biomass                       |
| `GrowthRelease`                              | Growth routed to products, including inorganic pools |
| `Biosynthesis`                               | Growth and consumption retained as reference biomass |
| `Tendency`                                   | Net biological tendency in runtime tracer order      |
| `Light`, `Temperature`, `NutrientLimitation` | Compiled environmental factors of growth             |
| `NutrientResponse`, `QuotaResponse`          | Individual nutrient-response factors of growth       |

### Select rates and tracers

For an Onyx model `bgc`, select production and grazing losses for all phytoplankton:

```julia
using Agate.Diagnostics

rates = biogeochemical_diagnostics(bgc, (NPP, GrazingLoss); tracer=:P)
```

This prepares separate outputs such as `NPP_P_1` and `GrazingLoss_P_1` for each
size class. Use `tracer=:P_1` for one class, or select components, PFTs or collections
of names. Exact tracer names take precedence; use explicit tracer names for ambiguous groups.

`GrazingLoss` and `MortalityLoss` report positive losses. To obtain the signed
contribution of grazing to a tracer, select the process itself:

```julia
biogeochemical_diagnostics(bgc, Grazing; tracer=:P_1)
```

Process names and types select signed contributions including their factors.
Factor selectors instead return dimensionless growth factors. `Tendency` returns
the net biological contribution in tracer order, including zero for tracers without routes.

### Specific rates

To obtain production per unit biomass (s⁻¹):

```julia
biogeochemical_diagnostics(bgc, NPP; tracer=:P_1, specific=true)
```

In a variable-quota model, use `normalize_by=:P_1_carbon` instead to choose an
explicit denominator. Normalization is analytical, including zero-biomass limits
where defined. Unsupported or ambiguous choices raise an error; implemented
singular limits return `NaN`.

Sum absolute rates across compatible classes. For a community-specific rate,
divide summed production or loss by total biomass.

### Production conventions

Rates use native inventory units per second (nitrogen for Onyx). With implicit
respiration, light-driven growth before product routing provides an NPP proxy.
`GrowthRelease` includes both organic and inorganic growth products.

Models with explicit photosynthesis or respiration define NPP through a signed
production mapping; `Photosynthesis` and `Respiration` each require their own mapping.
Providers use `ModelFamilies.production_processes(family)`, or authors supply
`construct(definition; production_mapping=...)`. Construction validates these mappings.

## OceanBioME and Oceananigans

Use [`biogeochemical_fields`](@ref Agate.Diagnostics.biogeochemical_fields) to select live diagnostic fields:

```julia
outputs = biogeochemical_fields(model, (NPP, GrazingLoss, MortalityLoss); tracer=:P)
```

Pass `outputs` to an Oceananigans output writer. `TimeInterval` records instantaneous
rates; `AveragedTimeInterval` averages rates during integration. For NPD coupling,
these fields describe the Agate component. Local evaluators prepared from an `NPDPlankton`
adapter use its underlying runtime's complete tracer state (including virtual exchange
pools) and auxiliary fields (including dependencies); live fields resolve these automatically.
See the [Onyx example](@ref process_diagnostics_example)
for the complete simulation and plotting workflow.

## SciML

The [SciML box model example](@ref sciml_box_model_example) shows how to prepare
rates with [`biogeochemical_diagnostics`](@ref Agate.Diagnostics.biogeochemical_diagnostics) and integrate them with
`ode_problem(...; diagnostics=rates)`. The cumulative diagnostics start at zero,
follow the tracer state in `keys(rates)` order, and participate in solver error
control. This supports differentiable integral objectives. The default
`diagnostics=()` retains the prognostic-only ODE. Prepare evaluators for the underlying
Agate runtime when integrating an NPD component. Reuse an evaluator with updated
parameters of the same model construction; prepare a new one after reconstruction.
When remaking an augmented problem with `u0=...`, supply all tracer and cumulative
state values. Construct a new problem to reset cumulative variables to zero.

For instantaneous rates, use `(u, t, integrator) -> rates(bgc, u; auxiliary, t)`
with SciML's `SavingCallback` (DiffEqCallbacks.jl), `SavedValues` and a sampling
schedule. With active parameters, evaluate using
`parameterized(bgc, integrator.p; active_parameters)` to read the current parameters.
See the [API reference](@ref Agate.Diagnostics.biogeochemical_diagnostics) for
arguments and output names.

## Custom quantities

Define a selector type and extend [`diagnostic_terms`](@ref Agate.Diagnostics.diagnostic_terms)
to combine existing rate terms under output labels such as `:community`. The hook
runs during preparation and specifies the quantity's process selection and normalization
rules. Custom quantities use the same SciML and live-field interfaces as built-in selectors.

For individual interactions, [`realized_rates`](@ref Agate.Introspection.realized_rates)
provides participants, gross rates and signed tracer routes. Reuse its numerical
terms in the same hook; select the intended inventory explicitly for quota models.
