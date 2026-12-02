# [Biogeochemical diagnostics](@id biogeochemical_diagnostics_guide)

Analyse the biological rates and environmental factors driving a simulated ecosystem.
Agate evaluates diagnostics from saved model states using the same equations and
parameters as the simulation. The [Onyx box model example](@ref process_diagnostics_example)
illustrates the workflow and plots plankton concentrations, production and losses.

## Evaluate a simulation

Use the constructed model `bgc` and its saved simulation results. For example, diagnose
primary production, grazing losses and mortality in a phytoplankton group `P`:

```julia
using Agate.Diagnostics

npp = biogeochemical_diagnostics(bgc, results, NPP; tracer=:P, auxiliary)
grazing = biogeochemical_diagnostics(bgc, results, GrazingLoss; tracer=:P, auxiliary)
mortality = biogeochemical_diagnostics(bgc, results, MortalityLoss; tracer=:P, auxiliary)
```

For OceanBioME box models, `results` is a named tuple of `FieldTimeSeries` for the
model tracers and any saved auxiliary fields. Each series must contain one grid cell
and share the same sampling times. Supply any remaining drivers through `auxiliary`,
for example `auxiliary=(PAR=100.0,)` for constant irradiance. For a SciML solution,
pass the solution as `results` and supply the original auxiliary forcing. Use the
realized or parameterized model that generated the trajectory.

The optional `times` keyword selects saved box-model times or evaluates a SciML
solution at the requested times.

## Online spatial diagnostics

Construct computed fields from a live Oceananigans model (including Agate-backed
OceanBioME NPD models). For example, write monthly averaged phytoplankton production
and losses using the existing Oceananigans output machinery:

```julia
outputs = biogeochemical_fields(model, (NPP, GrazingLoss, MortalityLoss); tracer=:P)
simulation.output_writers[:biology] = JLD2Writer(
    model, outputs; filename="biology.jld2", schedule=AveragedTimeInterval(30day),
)
```

The named tuple contains fields such as `NPP_P_1`. Use `TimeInterval` instead for
instantaneous output, or `compute!(outputs.NPP_P_1)` for direct evaluation. Rates
are recomputed from the live state when sampled; averaged rates therefore account
for changes in the drivers within the output interval. For coupled NPD models these
are Agate's biological contributions, including virtual exchange fluxes, rather than
all native OceanBioME or physical tendencies. The saved box-model and SciML workflows
use the same rate expressions and require complete tracer states.

## Scientific quantities

Standard rates are grouped by reference biomass tracer; grazing and mortality losses
are positive magnitudes. The Darwin3 counterparts below apply when the model
represents the corresponding physiology and the reference inventory is carbon.

| Selector | Interpretation | Darwin3 diagnostic |
| --- | --- | --- |
| `NPP` | Net photosynthetic production before exudation | `PP` |
| `Photosynthesis` | Explicit gross photosynthetic fixation | `PC` (specific) |
| `Respiration` | Explicit respiratory loss | `Resp` |
| `GrazingLoss` | Prey removed by grazing | `GR` |
| `GrazingGain` | Assimilation by grazers | `GrGn`, `GrGC` (specific) |
| `HeterotrophicProduction` | Assimilation of non-living substrates | `HP` (model-dependent) |
| `MortalityLoss` | Mortality of reference biomass | `Mort` |
| `Exudation` | Growth routed away from reference biomass | `EXU` |
| `Biosynthesis` | Growth and consumption retained as reference biomass | `BioSyn` (model-dependent) |
| `Tendency` | Net biological tendency per tracer | `gECO` |
| `Light`, `Temperature`, `NutrientLimitation` | Compiled growth factors | `fIph`, `fTph`, `fnut` |
| `NutrientResponse`, `QuotaResponse` | Individual nutrient-response factors | `limN`, `limP`, etc. |

See the [Darwin3 diagnostic definitions](https://darwin3.readthedocs.io/en/latest/phys_pkgs/darwin.html#diagnostics).

Light-driven `Growth` provides a proxy for NPP before product routing when respiration
is implicit. In a nitrogen-based model such as Onyx, this is production in nitrogen
units, and comparison with carbon production requires an appropriate conversion.
Models with explicit fixation and respiration can define their production diagnostics
through their scientific provider. `Photosynthesis` and `Respiration` require such
explicit mappings.

## Select processes and tracers

A model-defined process name or type (`Growth`, `Grazing`, `Mortality`, `Consumption`,
`NutrientUptake`, `Remineralization`) selects the corresponding compiled processes.
Use a tuple of names or types to select several processes.

```julia
growth = biogeochemical_diagnostics(bgc, results, Growth; tracer=:P, auxiliary)
budget = biogeochemical_diagnostics(bgc, results, Tendency; tracer=:P_1, auxiliary)
```

Process selectors return signed contributions summed per affected tracer. `Tendency`
combines all biological processes. The optional `tracer` filter selects a tracer,
size class, component, PFT or tuple of names; `:P` selects a phytoplankton group and
`:P_1` selects one size class. Use standard selectors such as `NPP` and `GrazingLoss`
for production before routing or for separate gains and losses.

## Specific rates and units

Set `specific=true` to obtain a biomass-specific rate, for example the grazing loss
per unit phytoplankton biomass:

```julia
specific = biogeochemical_diagnostics(
    bgc, results, GrazingLoss; tracer=:P_1, specific=true, auxiliary,
)
```

Rates use native inventory units per second. Specific rates per unit of the output
tracer are in s⁻¹. Use `normalize_by` for a different realized tracer, for example
nitrogen uptake per unit of carbon in a variable-quota model:

```julia
uptake = biogeochemical_diagnostics(
    bgc, results, NutrientUptake;
    tracer=:P_1_nitrogen, normalize_by=:P_1_carbon, auxiliary,
)
```

This rate has units of mmol N (mmol C)⁻¹ s⁻¹. `normalize_by` takes precedence over
`specific` and applies to every selected contribution. Agate evaluates analytical
rate factors, including zero-biomass limits where defined. Singular limits return
`NaN` where implemented; unsupported or ambiguous normalizations raise an error.
Limitation factors are dimensionless.

## Interpret and plot the results

Each result contains `times`, `keys` and `values`. At each sampled time, `values`
contains a tuple of diagnostic values ordered by `keys`. Rate keys are tracer names;
factor keys identify individual process/factor contributions.
Sum compatible volumetric rates to obtain community totals, for example:

```julia
total_production = sum.(npp.values)
```

Specific rates across size classes are not additive. Compute community-specific
rates using total production or loss divided by the corresponding total biomass
where that biomass is positive. Average evaluated rates over time rather than
re-evaluating the rate laws using time-averaged tracer concentrations.

See the [plotted box model example](@ref process_diagnostics_example) and the
[API reference](@ref Agate.Diagnostics.biogeochemical_diagnostics).
