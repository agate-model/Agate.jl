# [Biogeochemical diagnostics](@id biogeochemical_diagnostics_guide)

Agate evaluates selected biological rates and environmental factors from the same
compiled expressions as the prognostic model. The [Onyx box model example](@ref process_diagnostics_example)
shows how to record and plot tracer concentrations, production and losses during a simulation.

## Diagnostic quantities

| Selector                                     | Interpretation                                       |
|:-------------------------------------------- |:---------------------------------------------------- |
| `NPP`                                        | Net photosynthetic production before exudation       |
| `Photosynthesis`                             | Gross photosynthetic fixation                        |
| `Respiration`                                | Respiratory loss                                     |
| `GrazingLoss`                                | Prey removed by grazing                              |
| `GrazingGain`                                | Assimilation by grazers                              |
| `HeterotrophicProduction`                    | Assimilation of non-living substrates                |
| `MortalityLoss`                              | Mortality of reference biomass                       |
| `Exudation`                                  | Growth routed away from reference biomass            |
| `Biosynthesis`                               | Growth and consumption retained as reference biomass |
| `Tendency`                                   | Net biological tendency per tracer                   |
| `Light`, `Temperature`, `NutrientLimitation` | Compiled environmental factors                       |
| `NutrientResponse`, `QuotaResponse`          | Individual nutrient-response factors                 |

Standard rates are grouped by reference biomass tracer. Grazing and mortality losses
are positive magnitudes. With implicit respiration, light-driven growth provides an
NPP proxy before product routing. `Photosynthesis` and `Respiration` require explicit
provider-defined production mappings. Rates use native inventory units per second (nitrogen rather than
carbon for Onyx); limitation factors are dimensionless.

Select individual process names or types (e.g. `Growth`, `Grazing`, `Mortality`,
`NutrientUptake`) for signed tracer contributions. The `tracer` keyword selects a tracer,
size class, component, PFT or tuple of names; `:P` selects all phytoplankton and `:P_1`
selects one size class in Onyx. A tuple of diagnostic selectors returns separate named quantities.

Set `specific=true` for rates per unit of the output tracer (s⁻¹), or use
`normalize_by=:P_1_carbon` to select a different denominator in a variable-quota model.
Analytical normalization includes zero-biomass limits where defined; unsupported or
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
these fields describe the Agate component. See the [Onyx example](@ref process_diagnostics_example)
for the complete simulation and plotting workflow.

## SciML

The [SciML box model example](@ref sciml_box_model_example) shows how to prepare
rates with [`biogeochemical_diagnostics`](@ref Agate.Diagnostics.biogeochemical_diagnostics) and integrate them with
`ode_problem(...; diagnostics=rates)`. The cumulative diagnostics start at zero,
follow the tracer state in `keys(rates)` order, and participate in solver error
control. This supports differentiable integral objectives. The default
`diagnostics=()` retains the prognostic-only ODE.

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
