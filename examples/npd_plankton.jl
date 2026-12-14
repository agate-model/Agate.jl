# # [A seasonal bloom in an OceanBioME box model](@id npd_plankton_example)
#
# Where does the nitrogen in a phytoplankton bloom go? Follow one population
# for a year in a well-mixed parcel of water. Agate describes growth and
# mortality. OceanBioME's LOBSTER recycles the nitrogen released by dying cells.

using Agate
using Agate.Components: Plankton, Pool
using Agate.Processes:
    Growth,
    Light,
    Smith,
    Monod,
    NutrientResponse,
    Mortality,
    LinearMortality,
    ModelDefinition
using Agate.Parameters: Parameter
using Agate.Construction: construct
using Agate.Integrations: NPDPlankton
using OceanBioME: BoxModelGrid, BoxModel, PrescribedPhotosyntheticallyActiveRadiation
using OceanBioME.Models.NutrientsPlanktonDetritusModels: LOBSTER
using Oceananigans
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Fields: FunctionField
using Oceananigans.Units: day, hour

# ## Define the plankton
#
# Start with the Monod growth model from [Defining models](@ref defining_models_guide).
# Name the nutrient `NO₃` to match LOBSTER's nitrate tracer. Add a light
# response to growth and route mortality to dissolved organic matter.

components = (;
    NO₃=Pool(:nitrogen),
    dissolved_waste=Pool(:nitrogen),
    P=Plankton(;
        states=(; nitrogen=:nitrogen), reference_state=:nitrogen, size_structure=[1.0]
    ),
)

growth = Growth(;
    plankton=:P,
    reference_resource=:NO₃,
    bindings=(; maximum_rate=:growth_rate),
    factors=(;
        light=Light(Smith(); driver=:PAR),
        nutrients=NutrientResponse(
            Monod(); resource=:NO₃, bindings=(; half_saturation=:half_saturation)
        ),
    ),
)
mortality = Mortality(
    LinearMortality();
    plankton=:P,
    products=:dissolved_waste,
    bindings=(; rate=:mortality_rate),
)
nothing #hide

# Growth and mortality rates are in s⁻¹. The light response has an initial
# slope `alpha` in s⁻¹ per W m⁻². The half-saturation concentration is in mmol N m⁻³.

parameter_definitions = (;
    growth_rate=Parameter(0.5 / day),
    alpha=Parameter(0.006 / day),
    half_saturation=Parameter(0.2),
    mortality_rate=Parameter(0.08 / day),
)
definition = ModelDefinition(;
    components, processes=(; growth, mortality), parameter_definitions
)
nothing #hide

# ## Connect the plankton to LOBSTER
#
# `NPDPlankton` tells OceanBioME which population Agate supplies and which
# nutrient it consumes. The settings give the carbon and chlorophyll ratios
# per unit nitrogen. Only the living population adds a tracer.

grid = BoxModelGrid()
plankton = NPDPlankton(
    construct(definition; grid);
    owned_components=(:P,),
    phytoplankton_components=(:P,),
    nutrient_tracers=(:NO₃,),
    settings=(carbon_ratio=6.56, chlorophyll_ratio=1.31),
)
required_biogeochemical_tracers(plankton)

# We start in midwinter. Photosynthetically active radiation (PAR) rises
# from 2 to 122 W m⁻² and falls again. Sharing a clock with the box keeps
# the prescribed light field in step with the simulation.

seasonal_light(t) = 2 + 60 * (1 - cos(2π * t / (365day)))
clock = Clock(; time=0.0)
PAR = FunctionField{Center,Center,Center}(seasonal_light, grid; clock)
light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR)
bgc = LOBSTER(grid; plankton, light_attenuation)
required_biogeochemical_tracers(bgc.underlying_biogeochemistry)

# LOBSTER supplies the nitrate, ammonium and detritus tracers.
# `dissolved_waste` sends a flux into `DOM`, so it needs no initial concentration.

# ## Run for one year
#
# Initialise concentrations in mmol N m⁻³. Advance the box in hourly steps
# and save the tracer concentrations once a day.

box = BoxModel(; biogeochemistry=bgc, clock)
set!(box; NO₃=1.0, P_1=0.1, NH₄=0.0, DOM=0.0, sPOM=0.0, bPOM=0.0)

filename = "npd_plankton_box.jld2"
simulation = Simulation(box; Δt=hour, stop_time=365day, verbose=false)
simulation.output_writers[:fields] = JLD2Writer(
    box, box.fields; filename, schedule=TimeInterval(day), overwrite_files=true
)
run!(simulation)
nothing #hide

# ## Follow nitrogen through the bloom
#
# Read the daily output with the [plotting helpers](@ref plotting_helpers).
# The two particulate pools stay empty because all mortality goes to DOM.

using CairoMakie:
    Figure, Axis, lines!, band!, axislegend, hidexdecorations!, rowsize!, Relative
include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: load_box_timeseries

times, n = load_box_timeseries(filename, (:NO₃, :P_1, :DOM, :NH₄))
time_days = times ./ day
light = seasonal_light.(times)

fig = Figure(; size=(900, 600), fontsize=16)
sun = Axis(fig[1, 1]; ylabel="PAR (W m⁻²)", title="Seasonal light", titlealign=:left)
band!(sun, time_days, 0 .* light, light; color=(:goldenrod, 0.18))
lines!(sun, time_days, light; color=:darkgoldenrod, linewidth=3)
hidexdecorations!(sun; grid=false)
rowsize!(fig.layout, 1, Relative(0.28))

ax = Axis(
    fig[2, 1];
    xlabel="Time (days)",
    ylabel="Nitrogen (mmol N m⁻³)",
    title="Nitrogen uptake and recycling",
    titlealign=:left,
)
lines!(ax, time_days, n.P_1; label="Phytoplankton", color=:seagreen, linewidth=3)
lines!(ax, time_days, n.NO₃; label="Nitrate", color=:royalblue, linewidth=3)
lines!(ax, time_days, n.DOM; label="Dissolved organic matter", color=:sienna, linewidth=3)
lines!(ax, time_days, n.NH₄; label="Ammonium", color=:darkorchid, linewidth=3)
axislegend(ax; position=:rt, framevisible=false)
fig

# Phytoplankton peak near day 90, long before the brightest day of the year.
# As nitrate runs low, growth slows and mortality transfers nitrogen into DOM.
# LOBSTER converts DOM to ammonium and then ammonium to nitrate. Nitrate
# accumulates again as light declines and uptake slows.
#
# For a size-structured community with grazing and bacteria, explore
# [FrankenLOBSTER.jl](@ref FrankenLOBSTER).
