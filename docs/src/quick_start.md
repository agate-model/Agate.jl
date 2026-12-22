# Quick start

This tutorial runs a plankton ecosystem model for three years and plots how
the plankton and nutrients change over time.

We use [Onyx](@ref Onyx) for the biological model, and
[OceanBioME.jl](https://oceanbiome.github.io/OceanBioME.jl/stable/) with
[Oceananigans.jl](https://clima.github.io/OceananigansDocumentation/stable/)
to run the simulation.

Install the packages needed to run the simulation in your Julia environment
(the documentation build already installs them):

```julia
using Pkg
Pkg.add(["Agate", "OceanBioME", "Oceananigans"])
```

For a standalone ODE without OceanBioME, see
[Onyx in a SciML box model](@ref sciml_box_model_example).

## Load dependencies

```@example quickstart

using Agate
using Agate: Onyx
using Agate.Introspection: tracer_names
using OceanBioME
using OceanBioME: Biogeochemistry
using Oceananigans
using Oceananigans.Fields: FunctionField
using Oceananigans.Units
```

## Loading documentation helper functions

The [documentation plotting helpers](@ref plotting_helpers) were written for
Agate's documentation examples. They use Oceananigans (installed above) to read
saved output and CairoMakie to plot it. To run the plotting code in your own
Julia environment, install CairoMakie:

```julia
using Pkg
Pkg.add("CairoMakie")
```

CairoMakie is already included in the documentation environment. Load the
package and the helpers to plot the simulation results:

```@example quickstart
using CairoMakie
include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: load_box_timeseries, plot_tracer_timeseries
nothing #hide
```

## Construct the ecosystem

The default Onyx community contains two phytoplankton and two zooplankton
size classes. Its required tracer names are available by introspection:

```@example quickstart

bgc = Onyx.construct()
nothing #hide

println(tracer_names(bgc))
nothing #hide
```

You can explore other size structures and interaction parameters through
[Configuring existing models](@ref configuring_models_guide).

Prescribe seasonal photosynthetically active radiation (PAR) at 10 m depth
using the example light helper and OceanBioME's light interface.

```@example quickstart
include(pkgdir(Agate, "examples", "light_helpers.jl"))
using .AgateExampleLight: CyclicalPAR

grid = BoxModelGrid()
clock = Clock(; time=zero(grid))
PAR = FunctionField{Center,Center,Center}(CyclicalPAR(-10), grid; clock)
light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR)
nothing #hide
```

Combine the ecosystem and light models with OceanBioME, then create an
Oceananigans box model:

```@example quickstart

bgc_model = Biogeochemistry(bgc; light_attenuation=light_attenuation)
nothing #hide

full_model = BoxModel(; grid, clock, biogeochemistry=bgc_model)
nothing #hide
```

## Run and save the simulation

Set the initial nitrogen-based tracer concentrations (mmol N per cubic metre),
integrate for three years, and save daily fields for plotting:

```@example quickstart

set!(full_model; N=7.0, P_1=0.01, Z_1=0.01, P_2=0.1, Z_2=0.01, D=0.01)

simulation = Simulation(full_model; Δt=240minutes, stop_time=1095days)
nothing #hide

filename = "quick_start.jld2"

simulation.output_writers[:fields] = JLD2Writer(
    full_model,
    full_model.fields;
    filename=filename,
    schedule=TimeInterval(1day),
    overwrite_files=true,
)

run!(simulation)
nothing #hide
```

## Plot the tracer histories

The shared plotting functions read the saved tracer histories and display one
panel per tracer.

```@example quickstart
tracer_syms = tracer_names(bgc)
times, timeseries = load_box_timeseries(filename, tracer_syms)
plot_tracer_timeseries(times / day, timeseries; size=(1200, 800), fontsize=24, linewidth=3)
```

## Next steps

  - [Change parameters, plankton sizes and interactions](@ref configuring_models_guide),
    or [save and replay a configuration](@ref export_model_recipe).
  - [Simulate a seasonal bloom with OceanBioME](@ref npd_plankton_example)
    or explore the larger [FrankenLOBSTER.jl community](@ref FrankenLOBSTER).
  - [Record biological diagnostics](@ref biogeochemical_diagnostics_guide),
    [differentiate a model](@ref forward_mode_ad_box_model_example), or
    [define your own model](@ref defining_models_guide).
