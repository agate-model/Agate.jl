# Quick start

Run a ready-to-use [Onyx.jl](@ref Onyx) ecosystem model in a well-mixed
OceanBioME simulation. You can change its biological parameters and size
structure through the [model constructor](@ref configuring_models_guide),
without defining a new model.

!!! info

    Agate.jl is designed to interface with [Oceananigans.jl](https://clima.github.io/OceananigansDocumentation/stable/) and [OceanBioME.jl](https://oceanbiome.github.io/OceanBioME.jl/stable/). We thus recommend familiarizing yourself with their user interface.

For a standalone ODE simulation, see [Running a box model with SciML](@ref sciml_box_model_example).

### Loading dependencies

```@example quickstart

using Agate
using Onyx
using Agate.Library.Light
using OceanBioME
using OceanBioME: Biogeochemistry
using Oceananigans
using Oceananigans.Fields: FunctionField
using Oceananigans.Units
using CairoMakie
```

### Model setup

First, we construct our ecosystem model.
Here, we use the default Onyx.jl ecosystem model with two phytoplankton and
two zooplankton size classes.

```@example quickstart

bgc = Onyx.construct()
using Agate.Introspection: tracer_names
nothing #hide

# Inspect the required tracer names.
println(tracer_names(bgc))
nothing #hide
```

You can explore other size structures and interaction parameters through
[Configuring existing models](@ref configuring_models_guide).

Next, we define a light field using Oceananigans and wrap it with OceanBioME's
prescribed-PAR interface. Here we use Agate's seasonal PAR helper at 10 m depth:

```@example quickstart
grid = BoxModelGrid()
clock = Clock(; time=zero(grid))
PAR = FunctionField{Center,Center,Center}(CyclicalPAR(-10), grid; clock)
light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR)
nothing #hide
```

These two models are then combined using OceanBioME.jl

```@example quickstart

bgc_model = Biogeochemistry(bgc; light_attenuation=light_attenuation)
nothing #hide

full_model = BoxModel(; grid, clock, biogeochemistry=bgc_model)
nothing #hide
```

And finally simulated using Oceananigans.jl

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

### Plotting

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

axs = []
for (idx, sym) in enumerate(tracer_syms)
    ax = Axis(
        fig[floor(Int, (idx - 1) / 2), Int((idx - 1) % 2)];
        ylabel=string(sym),
        xlabel="Days",
        title="$(sym) concentration (mmol N / m³)",
    )
    push!(axs, ax)
    lines!(ax, times / day, getproperty(timeseries, sym); linewidth=3)
end

fig
```

## Next steps

  - [Change parameters, plankton sizes, or interactions](@ref configuring_models_guide).
  - [Choose FrankenLOBSTER.jl](@ref FrankenLOBSTER) for a coupled plankton–nutrient–detritus model.
  - [Record biological diagnostics](@ref biogeochemical_diagnostics_guide) or
    [define your own model](@ref defining_models_guide).
