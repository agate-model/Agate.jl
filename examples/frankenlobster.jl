# # [FrankenLOBSTER in an OceanBioME box model](@id frankenlobster_example)

# FrankenLOBSTER combines plankton processes modelled by Agate with nutrient and
# detritus cycling from OceanBioME's [`LOBSTER`](https://oceanbiome.github.io/OceanBioME.jl/stable/model_components/biogeochemical/LOBSTER/).
# Here we follow a coupled ecosystem in one well-mixed water parcel for a year.

using Agate
using FrankenLOBSTER
using OceanBioME
using OceanBioME.Models.NutrientsPlanktonDetritusModels: LOBSTER
using Oceananigans
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Fields: ConstantField
using Oceananigans.Units: day, hours
using CairoMakie

# ## Loading documentation helper functions

# The [documentation plotting helpers](@ref plotting_helpers) load and plot
# saved tracer concentrations.

include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: load_box_timeseries, plot_tracer_timeseries

# ## Construct the coupled ecosystem

# FrankenLOBSTER supplies the living plankton. OceanBioME's LOBSTER supplies
# inorganic nutrients and dissolved and particulate organic matter.
grid = BoxModelGrid()
plankton = FrankenLOBSTER.construct_plankton(; grid)
nothing #hide

# Photosynthetically active radiation (PAR) is held at 100 W m⁻².
light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100.0))
bgc = LOBSTER(grid; plankton, light_attenuation)
nothing #hide

required_biogeochemical_tracers(bgc.underlying_biogeochemistry)

# ## Set up the OceanBioME box model

# `BoxModel` integrates the coupled biogeochemical model without spatial
# transport. All tracers start from the concentrations specified below
# (mmol N m⁻³, except temperature in °C).
model = BoxModel(; biogeochemistry=bgc)
nothing #hide
set!(
    model;
    NO₃=7.0,
    NH₄=0.1,
    DOM=0.1,
    sPOM=0.01,
    bPOM=0.01,
    T=20.0,
    P_1=0.01,
    P_2=0.01,
    Z_1=0.02,
    Z_2=0.02,
    H_1=0.01,
)

# ## Run the model and save daily output

filename = "frankenlobster_box.jld2"
simulation = Simulation(model; Δt=1hours, stop_time=365day, verbose=false)
nothing #hide

simulation.output_writers[:fields] = JLD2Writer(
    model, model.fields; filename, schedule=TimeInterval(1day), overwrite_files=true
)

run!(simulation)
nothing #hide

# ## Plot nutrients, detritus and plankton

# The first figure shows the OceanBioME nutrient and detritus pools, and
# the second shows the plankton size classes supplied by FrankenLOBSTER.
nonliving_tracers = (:NO₃, :NH₄, :DOM, :sPOM, :bPOM)
living_tracers = (:P_1, :P_2, :Z_1, :Z_2, :H_1)
times, timeseries = load_box_timeseries(filename, (nonliving_tracers..., living_tracers...))
@assert length(times) > 1 #hide
@assert all(series -> all(isfinite, series), values(timeseries)) #hide
nothing #hide

# ### OceanBioME nutrient and detritus pools

plot_tracer_timeseries(
    times / day,
    timeseries;
    tracers=nonliving_tracers,
    size=(900, 680),
    title="Nutrients and detritus",
)

# ### FrankenLOBSTER plankton

plot_tracer_timeseries(
    times / day,
    timeseries;
    tracers=living_tracers,
    size=(900, 680),
    title="Living plankton",
)

# ## Save and reconstruct the plankton configuration

# A recipe records the plankton formulation, sizes, parameters and settings.
# Reconstructing it yields a plankton component that can be coupled to LOBSTER
# again with the same grid.
_, recipe = FrankenLOBSTER.construct_plankton_plus_recipe(; grid)
replayed = FrankenLOBSTER.construct_plankton(recipe; grid)
nothing #hide

required_biogeochemical_tracers(replayed)
