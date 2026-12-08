# # [FrankenLOBSTER in an OceanBioME box model](@id frankenlobster_example)

# FrankenLOBSTER combines plankton processes modelled by Agate with nutrient and
# detritus cycling from OceanBioME's [`LOBSTER`](https://oceanbiome.github.io/OceanBioME.jl/stable/model_components/biogeochemical/LOBSTER/).
# A box model follows the ecosystem in one well-mixed water parcel.

using Agate
using FrankenLOBSTER
using OceanBioME
using OceanBioME.Models.NutrientsPlanktonDetritusModels: LOBSTER
using Oceananigans
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Fields: ConstantField
using Oceananigans.Units: day, hours

# ## Construct the coupled ecosystem

# Agate provides the living plankton, while LOBSTER supplies nutrients and detritus.
grid = BoxModelGrid()
plankton = FrankenLOBSTER.construct(; grid)
nothing #hide

# Photosynthetically active radiation (PAR) is held at 100 W m⁻².
light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100.0))
bgc = LOBSTER(grid; plankton, light_attenuation)
nothing #hide

required_biogeochemical_tracers(bgc.underlying_biogeochemistry)

# ## Run the box model for one year

model = BoxModel(; grid, biogeochemistry=bgc)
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

simulation = Simulation(model; Δt=1hours, stop_time=365day, verbose=false)
nothing #hide
run!(simulation)
nothing #hide

# ## Inspect the plankton community

# Final concentrations of the five living plankton tracers (mmol N m⁻³).
living_tracers = (:P_1, :P_2, :Z_1, :Z_2, :H_1)
final_living = NamedTuple{living_tracers}(
    Tuple(getproperty(model.fields, tracer)[1, 1, 1] for tracer in living_tracers)
)
final_living

# ## Save and reconstruct the model configuration

# A recipe records the plankton formulation, sizes, parameters and settings.
_, recipe = FrankenLOBSTER.construct_plus_recipe(; grid)
replayed = FrankenLOBSTER.construct(recipe; grid)
nothing #hide

required_biogeochemical_tracers(replayed)
