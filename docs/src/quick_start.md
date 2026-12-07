# Quick start

This tutorial runs a plankton ecosystem model for three years and plots how
the plankton and nutrients change over time.

We use [Onyx.jl](@ref Onyx) for the biological model, and
[OceanBioME.jl](https://oceanbiome.github.io/OceanBioME.jl/stable/) with
[Oceananigans.jl](https://clima.github.io/OceananigansDocumentation/stable/)
to run the simulation.

Install the packages in your Julia environment (the documentation build already
installs them):

```julia
using Pkg
Pkg.add(["Agate", "Onyx", "OceanBioME", "Oceananigans", "CairoMakie"])
```

For a standalone ODE without OceanBioME, use the
[SciML box-model example](@ref sciml_box_model_example).

## Load dependencies

```@example quickstart

using Agate
using Onyx
using Agate.Introspection: tracer_names
using Agate.Library.Light
using OceanBioME
using OceanBioME: Biogeochemistry
using Oceananigans
using Oceananigans.Fields: FunctionField
using Oceananigans.Units
using CairoMakie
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
using Agate's light helper and OceanBioME's light interface:

```@example quickstart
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

Load each tracer from the daily output and plot its concentration through time.
The plotting code is shown in full so the example can be run directly.

```@example quickstart

tracer_syms = tracer_names(bgc)

# Extract data for plotting
timeseries = (;
    (s => FieldTimeSeries(filename, string(s))[1, 1, 1, :] for s in tracer_syms)...
)
nothing #hide

# Create a figure
times = FieldTimeSeries(filename, string(first(tracer_syms))).times

fig = Figure(; size=(1200, 800), fontsize=24)

for (idx, sym) in enumerate(tracer_syms)
    ax = Axis(
        fig[floor(Int, (idx - 1) / 2), Int((idx - 1) % 2)];
        ylabel=string(sym),
        xlabel="Days",
        title="$(sym) concentration (mmol N / m³)",
    )
    lines!(ax, times / day, getproperty(timeseries, sym); linewidth=3)
end

fig
```

## Next steps

  - [Change parameters, plankton sizes and interactions](@ref configuring_models_guide),
    or [save and replay a configuration](@ref export_model_recipe).
  - [Explore the FrankenLOBSTER.jl model](@ref FrankenLOBSTER) and its coupled
    [OceanBioME example](@ref frankenlobster_example).
  - [Record biological diagnostics](@ref biogeochemical_diagnostics_guide),
    [differentiate a model](@ref forward_mode_ad_onyx_sensitivity_example), or
    [define your own model](@ref defining_models_guide).
