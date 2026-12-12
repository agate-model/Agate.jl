# # [1D BATS-like water column](@id 1D_column_example)

# We simulate two phytoplankton and two zooplankton size classes in a 200 m
# idealised BATS-like water column, with seasonal irradiance and vertical mixing.
# Oceananigans advances the physical and biological state, while OceanBioME
# couples the Onyx ecosystem to the column. Surface light and mixing follow
# the idealised BATS configuration developed for the
# [MASTS ASM 2026 modelling workshop](https://github.com/nanophyto/masts-asm-2026-modelling)
# (`oceanbiome/src/idealised_physics.jl`). The annual cycle begins in midwinter.
# Light attenuation and initial tracer concentrations are prescribed for Onyx.

using Agate
using Agate: Onyx
using Agate.Introspection: tracer_groups
using OceanBioME: Biogeochemistry, PrescribedPhotosyntheticallyActiveRadiation
using Oceananigans
using Oceananigans.Fields: FunctionField
using Oceananigans.Units: day, hour
using CairoMakie

grid = RectilinearGrid(; size=(1, 1, 20), extent=(20, 20, 200.0))
stop_time = 365day

# ## Seasonal light and mixing

# Surface photosynthetically active radiation (PAR, W m⁻²) varies from
# 2 in midwinter to 122 in midsummer. Within the Onyx column, light decreases
# exponentially with depth at a prescribed attenuation coefficient of 0.2 m⁻¹.
@inline surface_PAR(t) = 2 + 60 * (1 - cos(2π * t / (365day)))
@inline seasonal_PAR(x, y, z, t) = surface_PAR(t) * exp(0.2z)

# The prescribed mixed layer deepens to 140 m in winter and shoals to 15 m
# in summer. Diffusivity transitions smoothly from 5.1 × 10⁻³ m² s⁻¹ in the
# mixed layer to 10⁻⁴ m² s⁻¹ below it, over a 10 m transition scale.
@inline mixed_layer_depth(t) = -(15 + 125 * (1 + cos(2π * t / (365day))) / 2)

@inline seasonal_diffusivity(x, y, z, t) =
    1e-4 + 5e-3 * (1 + tanh((z - mixed_layer_depth(t)) / 10)) / 2

# Winter mixing extends to approximately 140 m, while the mixed layer shoals
# to 15 m in summer. The white curve marks the prescribed mixed-layer depth.
# Irradiance varies with season and depth.

times = 0:day:stop_time
depths = znodes(grid, Face())
irradiance = [seasonal_PAR(0, 0, z, t) for t in times, z in depths]
diffusivity = [seasonal_diffusivity(0, 0, z, t) for t in times, z in depths]

fig = Figure(; size=(900, 620))
ax = Axis(fig[1, 1]; xlabel="Time (days)", ylabel="Depth (m)", title="Irradiance")
heat = heatmap!(ax, times ./ day, depths, irradiance)
Colorbar(fig[1, 2], heat; label="W m⁻²")
ax = Axis(fig[2, 1]; xlabel="Time (days)", ylabel="Depth (m)", title="Vertical diffusivity")
heat = heatmap!(ax, times ./ day, depths, log10.(diffusivity))
lines!(ax, times ./ day, mixed_layer_depth.(times); color=:white)
Colorbar(fig[2, 2], heat; label="log₁₀(κ / m² s⁻¹)")
fig

# ## Ecosystem and physical model

# The size-structured ecosystem contains two phytoplankton and two
# zooplankton classes, dissolved nutrient and sinking detritus.
# Onyx sets the detritus sinking speed. The hydrostatic column uses explicit
# vertical diffusion and hourly Quasi-Adams–Bashforth time steps. The maximum
# vertical diffusion number κΔt/Δz² is 0.1836.

bgc = Onyx.construct(; grid, sinking_tracers=(; D=2 / day))
groups = tracer_groups(bgc)
closure = ScalarDiffusivity(; ν=seasonal_diffusivity, κ=seasonal_diffusivity)

clock = Clock(; time=zero(grid))
PAR = FunctionField{Center,Center,Center}(seasonal_PAR, grid; clock)
biology = Biogeochemistry(
    bgc; light_attenuation=PrescribedPhotosyntheticallyActiveRadiation(PAR)
)
model = HydrostaticFreeSurfaceModel(
    grid;
    clock,
    closure,
    biogeochemistry=biology,
    free_surface=Oceananigans.Models.ExplicitFreeSurface(),
    timestepper=:QuasiAdamsBashforth2,
)
initial_conditions = (; N=7.0, P_1=0.01, P_2=0.02, Z_1=0.03, Z_2=0.03, D=0.01)
set!(model; initial_conditions...)
nothing #hide

# ## One-year simulation

# Save daily tracer profiles so that the resulting seasonal distributions can
# be inspected after the simulation.

filename = "N2P2ZD_column.jld2"
simulation = Simulation(model; Δt=hour, stop_time)
simulation.output_writers[:profiles] = JLD2Writer(
    model, model.tracers; filename, schedule=TimeInterval(day), overwrite_files=true
)
run!(simulation)
nothing #hide

# ## Plankton and nutrient profiles

# Plot each tracer with a separate colour scale to reveal its depth–time
# structure. Detritus has a downward sinking velocity of 2 m per day.

timeseries = NamedTuple{keys(model.tracers)}(
    FieldTimeSeries(filename, string(field)) for field in keys(model.tracers)
)
tracer_names = [groups.plankton..., groups.nonplankton...]

fig = Figure(; size=(800, 1200), fontsize=16)
for (i, tracer) in enumerate(tracer_names)
    _, _, z_nodes = nodes(timeseries[tracer])
    saved_days = collect(timeseries[tracer].times ./ day)

    tracer_ax = Axis(
        fig[i, 1];
        title="$(tracer) concentration (mmol N m⁻³)",
        xlabel="Time (days)",
        ylabel="Depth (m)",
        limits=((0, stop_time / day), extrema(depths)),
    )
    tracer_heat = heatmap!(
        tracer_ax,
        saved_days,
        collect(z_nodes),
        Float32.(interior(timeseries[tracer], 1, 1, :, :)');
        rasterize=true,
    )
    Colorbar(fig[i, 2], tracer_heat)
end
save("N2P2ZD_column.png", fig)
fig
