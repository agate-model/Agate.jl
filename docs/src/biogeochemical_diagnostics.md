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

Use [`biogeochemical_fields`](@ref) to select live diagnostic fields:

```julia
outputs = biogeochemical_fields(model, (NPP, GrazingLoss, MortalityLoss); tracer=:P)
```

Pass `outputs` to an Oceananigans output writer. `TimeInterval` records instantaneous
rates; `AveragedTimeInterval` averages rates during integration. For NPD coupling,
these fields describe the Agate component. See the [Onyx example](@ref process_diagnostics_example)
for the complete simulation and plotting workflow.

## SciML

Use [`biogeochemical_diagnostics`](@ref) to prepare rates for sampling or integration:

```julia
rates = biogeochemical_diagnostics(bgc, NPP; tracer=:P)
prob = ode_problem(bgc, u0, tspan; auxiliary, diagnostics=rates)
sol = solve(prob, Tsit5(); saveat=[first(tspan), last(tspan)])
integrals = Array(sol)[(length(u0) + 1):end, :]
mean_rates = (integrals[:, end] - integrals[:, 1]) ./ (last(tspan) - first(tspan))
```

Diagnostic integrals are appended to the tracer state, initialized to zero, and ordered
by `keys(rates)`. They participate in solver error control and support differentiable
integral objectives. The default `diagnostics=()` retains the prognostic-only ODE.

For instantaneous sampling, pass `(u, t, integrator) -> rates(bgc, u; auxiliary, t)`
to SciML's `SavingCallback` (DiffEqCallbacks.jl) with `SavedValues` and a sampling schedule.
With active parameters, use `parameterized(bgc, integrator.p; active_parameters)` instead
of `bgc` in the callback. See the [API reference](@ref Agate.Diagnostics.biogeochemical_diagnostics)
for evaluator arguments and output names.
