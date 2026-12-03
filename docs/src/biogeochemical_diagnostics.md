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

Standard rates are grouped by reference biomass tracer. Grazing and mortality losses
are positive magnitudes. With implicit respiration, light-driven growth provides an
NPP proxy before product routing. Models with explicit photosynthesis or respiration
can declare signed production mappings using `ModelFamilies.production_processes(family)`
or `construct(definition; production_mapping=...)`. For these models, an NPP mapping
identifies net production explicitly. `Photosynthesis` and `Respiration` require their own
mappings. Mappings are validated at construction. Rates use native inventory units per
second (nitrogen rather than carbon for Onyx). Factor selectors describe growth and
are dimensionless; raw process contributions include the factors of their process.
`GrowthRelease` includes organic and inorganic products of growth.

Select individual process names or types (e.g. `Growth`, `Grazing`, `Mortality`,
`NutrientUptake`) for signed tracer contributions. The `tracer` keyword selects a tracer,
size class, component, PFT, or tuple or vector of names; `:P` selects all phytoplankton
and `:P_1` selects one size class in Onyx. Exact tracer names take precedence, and
ambiguous group names with different memberships require explicit realized tracers.
A tuple of diagnostic selectors returns separate named quantities. `Tendency` includes
zero contributions from selected tracers with no routes, in runtime tracer order.

Set `specific=true` for rates per unit of the output tracer (s⁻¹), or use
`normalize_by=:P_1_carbon` to select a different denominator in a variable-quota model.
These normalization options are mutually exclusive. Analytical normalization includes
zero-biomass limits where defined; unsupported or
ambiguous normalizations raise an error, and implemented singular limits return `NaN`.
Sum compatible absolute rates across classes; calculate community-specific rates from
summed production or loss and total biomass.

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
