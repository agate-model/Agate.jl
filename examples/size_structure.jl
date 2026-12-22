# # [Size structure example](@id size_structure_example)

# !!! info
#     This example uses [Oceananigans.jl](https://clima.github.io/OceananigansDocumentation/stable/) and [OceanBioME.jl](https://oceanbiome.github.io/OceanBioME.jl/stable/).
#     We recommend familiarizing yourself with their user interface if you intend to make changes to the physical model setup.

# This example changes the number of plankton size classes in the
# [Onyx](@ref Onyx) model.

# ## Loading dependencies
# The example uses Agate.jl, Oceananigans.jl, and OceanBioME.jl for the ecosystem simulation.
# CairoMakie.jl is used for plotting.

using Agate
using Agate: Onyx

using Agate.Introspection: tracer_names, plankton_tracers, plankton_diameters
using OceanBioME
using OceanBioME: Biogeochemistry
using Oceananigans
using Oceananigans.Fields: FunctionField
using Oceananigans.Units
using CairoMakie

# ## Loading documentation helper functions

# The light helper prescribes seasonal PAR at a fixed depth.

include(pkgdir(Agate, "examples", "light_helpers.jl"))
using .AgateExampleLight: CyclicalPAR

# The [documentation plotting helpers](@ref plotting_helpers) load and plot
# saved tracer time series.

include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: load_box_timeseries, plot_tracer_timeseries

nothing #hide

# ## Size specifications
#
# Onyx accepts a `size_structure` mapping from plankton roles to named PFTs.
# A PFT can have one or several size classes, each with an equivalent spherical
# diameter (ESD) in μm.
#
# | Value for a PFT (e.g. `P`) | Meaning |
# |:------------------------- |:------- |
# | `P=[4.0]` | One size class at 4 μm |
# | `P=[2.0, 4.0]` | Two size classes; explicit diameters are sorted |
# | `P=(n=3, min_esd=1.0, max_esd=10.0, spacing=:log)` | Three logarithmically spaced sizes |
# | `P=0` | Remove this PFT |
# | `P=1` or `P=nothing` | Invalid: use `[diameter]` for one size class |
#
# For example, `size_structure=(phytoplankton=(P=[4.0],),)` changes the
# phytoplankton size while an omitted `zooplankton` role keeps its defaults.
# Use `zooplankton=0` to remove that group. A model with remaining plankton
# must still have the processes and resources it needs.
#
# Named model families can provide multiple PFTs per component. For example,
# suppose the family defaults are `P=(small=[2.0], large=[10.0])`:
#
# | `plankton_pfts` override | Effect on `P` |
# |:----------------------- |:------------- |
# | `(P=(small=[4.0],),)` | Replace `small`; inherit `large` |
# | `(P=(large=0,),)` | Remove `large`; inherit `small` |
# | `(P=0,)` | Remove the entire `P` group |
#
# For a new model definition, [Scientific model concepts](@ref scientific_model_concepts_guide)
# explains the distinction between PFTs and size classes.
#
# ## Ecosystem model

# The plankton size structure is configured separately for phytoplankton and
# zooplankton. Here, phytoplankton are split into three SizeClasses spanning 1 to
# 10 μm equivalent spherical diameter (ESD), using logarithmic spacing.
phyto_size_structure = (n=3, min_esd=1, max_esd=10, spacing=:log)
nothing #hide

# Alternatively, an explicit array can be used.
# This zooplankton size structure also defines three SizeClasses, specifying the ESD of each SizeClass directly.
zoo_size_structure = [10.0, 32.0, 100.0]

size_structure = (;
    phytoplankton=(P=phyto_size_structure,), zooplankton=(Z=zoo_size_structure,)
)

bgc = Onyx.construct(; size_structure)
nothing #hide

# We can inspect the tracer names required by the model.

println(tracer_names(bgc))

# As well as the plankton sizes:

for (name, diameter) in zip(plankton_tracers(bgc), plankton_diameters(bgc))
    println(name, ": ", diameter, " μm")
end

# ## Physical model

# Next, we define the light model and combine it with the Agate.jl ecosystem model using OceanBioME.jl.
# The `BoxModelGrid` represents a well-mixed zero-dimensional water column.

grid = BoxModelGrid()
clock = Clock(; time=zero(grid))
PAR = FunctionField{Center,Center,Center}(CyclicalPAR(-10), grid; clock)
light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR)
nothing #hide

bgc_model = Biogeochemistry(bgc; light_attenuation)
nothing #hide

full_model = BoxModel(; grid, clock, biogeochemistry=bgc_model)
nothing #hide

# ## Initial conditions

set!(full_model; N=8.0, P_1=0.01, P_2=0.05, P_3=0.1, Z_1=0.01, Z_2=0.01, Z_3=0.01, D=0.01)

# ## Simulation

filename = "size_structure.jld2"

simulation = Simulation(full_model; Δt=240minutes, stop_time=1095days)
nothing #hide

simulation.output_writers[:fields] = JLD2Writer(
    full_model,
    full_model.fields;
    filename,
    schedule=TimeInterval(1day),
    overwrite_files=true,
)

run!(simulation)
nothing #hide

# ## Plotting

# Load the saved tracer concentrations and draw a panel for each tracer.

tracer_syms = tracer_names(bgc)
times, timeseries = load_box_timeseries(filename, tracer_syms)
fig = plot_tracer_timeseries(
    times / day, timeseries; size=(650, 520), fontsize=12, linewidth=1.5
)
fig

# See [Configuring existing models](@ref configuring_models_guide) for a short
# introduction to changing an existing model through its constructor.
