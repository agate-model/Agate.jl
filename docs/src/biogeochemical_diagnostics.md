# [Biogeochemical diagnostics](@id biogeochemical_diagnostics_guide)

Analyse biological rates and environmental factors during a simulation. Agate prepares
selected diagnostic expressions from the same compiled equations as the prognostic
model. The [Onyx box model example](@ref process_diagnostics_example) plots tracer
concentrations and rates recorded during integration.

## OceanBioME and Oceananigans

Construct computed fields from a live BoxModel or spatial Oceananigans model:

```julia
using Agate.Diagnostics

outputs = biogeochemical_fields(model, (NPP, GrazingLoss, MortalityLoss); tracer=:P)
simulation.output_writers[:biology] = JLD2Writer(
    model, outputs; filename="biology.jld2", schedule=AveragedTimeInterval(30day)
)
```

The named tuple contains fields such as `NPP_P_1`. Use `TimeInterval` for instantaneous
output. Oceananigans controls the sampling, averaging and output. Only requested
fields are evaluated. For coupled NPD models the rates describe the Agate component,
including virtual exchange fluxes. To record concentrations and rates together in
an OceanBioME BoxModel, pass `merge(model.fields, outputs)` to the writer.

## SciML box ODEs

Select the same quantities before integration. To calculate mean production or
losses, append cumulative diagnostic integrals to the ODE state:

```julia
using Agate.Runtime: ode_problem
using OrdinaryDiffEq: solve, Tsit5

rates = biogeochemical_diagnostics(bgc, (NPP, GrazingLoss, MortalityLoss); tracer=:P)
prob = ode_problem(bgc, u0, tspan; auxiliary, diagnostics=rates)
sol = solve(prob, Tsit5(); saveat=[first(tspan), last(tspan)])
integrals = Array(sol)[(length(u0) + 1):end, :]
means = (integrals[:, end] - integrals[:, 1]) ./ (last(tspan) - first(tspan))
mean_rates = NamedTuple{keys(rates)}(Tuple(means))
```

The initial condition `u0` contains only tracers; Agate initializes the appended
integrals to zero. The default `diagnostics=()` leaves the original ODE unchanged.
The shorter `diagnostics=(NPP, GrazingLoss)` selects all matching tracers. The same
active parameters and time-dependent auxiliary values are used for the tendencies
and diagnostic integrals. The additional variables participate in solver error
control. For a final-year mean, save the integrals at both ends of that year.

For instantaneous rates instead, use SciML's `SavingCallback` from DiffEqCallbacks
(install it in your application environment):

```julia
using DiffEqCallbacks: SavingCallback, SavedValues

rates = biogeochemical_diagnostics(bgc, NPP; tracer=:P)
prob = ode_problem(bgc, u0, tspan; auxiliary)
saved = SavedValues(typeof(first(tspan)), typeof(rates(bgc, u0; auxiliary, t=first(tspan))))
sample(u, t, integrator) = rates(bgc, u; auxiliary, t)
callback = SavingCallback(sample, saved; saveat=first(tspan):day:last(tspan))
sol = solve(prob, Tsit5(); callback, save_everystep=false)
```

Read instantaneous times and values from `saved.t` and `saved.saveval`. For active
parameters, evaluate `rates(parameterized(bgc, integrator.p; active_parameters=active), u; auxiliary, t)` inside `sample` (import `parameterized` from `Agate.Runtime`). This
uses the current parameter vector even when the problem is remade. For differentiable
integral objectives use the appended ODE states, rather than mutable callback storage.
The local evaluator can also be called in an instantaneous observation objective.

## Scientific quantities

Standard rates are grouped by reference biomass tracer; grazing and mortality losses
are positive magnitudes. The Darwin3 counterparts below apply when the model
represents the corresponding physiology and the reference inventory is carbon.

| Selector                                     | Interpretation                                       | Darwin3 diagnostic         |
|:-------------------------------------------- |:---------------------------------------------------- |:-------------------------- |
| `NPP`                                        | Net photosynthetic production before exudation       | `PP`                       |
| `Photosynthesis`                             | Explicit gross photosynthetic fixation               | `PC` (specific)            |
| `Respiration`                                | Explicit respiratory loss                            | `Resp`                     |
| `GrazingLoss`                                | Prey removed by grazing                              | `GR`                       |
| `GrazingGain`                                | Assimilation by grazers                              | `GrGn`, `GrGC` (specific)  |
| `HeterotrophicProduction`                    | Assimilation of non-living substrates                | `HP` (model-dependent)     |
| `MortalityLoss`                              | Mortality of reference biomass                       | `Mort`                     |
| `Exudation`                                  | Growth routed away from reference biomass            | `EXU`                      |
| `Biosynthesis`                               | Growth and consumption retained as reference biomass | `BioSyn` (model-dependent) |
| `Tendency`                                   | Net biological tendency per tracer                   | `gECO`                     |
| `Light`, `Temperature`, `NutrientLimitation` | Compiled growth factors                              | `fIph`, `fTph`, `fnut`     |
| `NutrientResponse`, `QuotaResponse`          | Individual nutrient-response factors                 | `limN`, `limP`, etc.       |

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
Use a tuple of selectors to return each selected quantity under its own name.

```julia
growth = biogeochemical_diagnostics(bgc, Growth; tracer=:P)
budget = biogeochemical_diagnostics(bgc, Tendency; tracer=:P_1)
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
specific = biogeochemical_diagnostics(bgc, GrazingLoss; tracer=:P_1, specific=true)
```

Rates use native inventory units per second. Specific rates per unit of the output
tracer are in s⁻¹. Use `normalize_by` for a different realized tracer, for example
nitrogen uptake per unit of carbon in a variable-quota model:

```julia
uptake = biogeochemical_diagnostics(
    bgc, NutrientUptake; tracer=:P_1_nitrogen, normalize_by=:P_1_carbon
)
```

This rate has units of mmol N (mmol C)⁻¹ s⁻¹. `normalize_by` takes precedence over
`specific` and applies to every selected contribution. Agate evaluates analytical
rate factors, including zero-biomass limits where defined. Singular limits return
`NaN` where implemented; unsupported or ambiguous normalizations raise an error.
Limitation factors are dimensionless.

## Interpret and plot the results

Live fields and prepared local evaluators use names composed of the selector and
tracer (or process/factor identity), with normalization suffixes. Sum compatible
volumetric rates to obtain community totals. For example, after saving instantaneous
production with the callback above:

```julia
total_production = sum.(saved.saveval)
```

Specific rates across size classes are not additive. Compute community-specific
rates using total production or loss divided by the corresponding total biomass
where that biomass is positive. Average evaluated rates over time rather than
re-evaluating the rate laws using time-averaged tracer concentrations.

See the [plotted box model example](@ref process_diagnostics_example) and the
[API reference](@ref Agate.Diagnostics.biogeochemical_diagnostics).
