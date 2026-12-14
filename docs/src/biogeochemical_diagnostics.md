# [Biogeochemical diagnostics](@id biogeochemical_diagnostics_guide)

Agate evaluates selected biological rates and environmental factors from the same
compiled expressions as the prognostic model. The [OceanBioME example](@ref process_diagnostics_example)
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
Factor selectors instead return dimensionless growth factors; composite factors
can expose individually selectable subfactors. The
[custom temperature-response tutorial](@ref custom_temperature_response_example)
evaluates a user-defined factor used in a box simulation. `Tendency` returns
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

Models with explicit photosynthesis or respiration define these quantities and NPP
through [`diagnostic_terms`](@ref Agate.Diagnostics.diagnostic_terms), the same hook
used by built-in and custom quantities.

## OceanBioME and Oceananigans

Select live diagnostic fields with [`biogeochemical_fields`](@ref Agate.Diagnostics.biogeochemical_fields):

```julia
outputs = biogeochemical_fields(model, (NPP, GrazingLoss, MortalityLoss); tracer=:P)
```

Record these fields using an Oceananigans output writer with `TimeInterval` for
instantaneous rates or `AveragedTimeInterval` for time averages. See
[Recording diagnostics with OceanBioME](@ref process_diagnostics_example) for the
complete simulation and plotting workflow.

## SciML

The [Onyx in a SciML box model](@ref sciml_box_model_example) example shows how to evaluate
and plot instantaneous rates at saved solution states. To integrate production or
loss rates during a solve, pass `diagnostics=rates` to
[`ode_problem`](@ref Agate.Runtime.ode_problem). Cumulative diagnostics are appended
to the tracer state in `keys(rates)` order.

To sample instantaneous rates during a solve, use SciML's `SavingCallback` with the
prepared evaluator. See [`biogeochemical_diagnostics`](@ref Agate.Diagnostics.biogeochemical_diagnostics)
for a sampling example, including active parameters.

## Custom quantities

The [`diagnostic_terms`](@ref Agate.Diagnostics.diagnostic_terms) docstring shows
how to define `TotalNPP` by summing production across size classes. Use it like
a built-in selector:

```julia
rates = biogeochemical_diagnostics(bgc, TotalNPP; tracer=:P)
```

This prepares one output, `TotalNPP_total`, for use with SciML or live fields.
[`process_terms`](@ref Agate.Diagnostics.process_terms) selects gross rates or routed
contributions with the same analytical normalization used by built-in quantities.
For pairwise grazing and other interaction-based quantities, [`realized_rate_records`](@ref Agate.Introspection.realized_rate_records)
provides participants, gross rates and signed tracer routes.
