# # [1D water column example](@id 1D_column_example)

# We simulate two phytoplankton and two zooplankton size classes in a 200 m
# North Atlantic water column, with seasonal irradiance and vertical mixing.
# Oceananigans advances the physical and biological state, while OceanBioME
# couples the Onyx ecosystem to the column. The shared
# [column configuration](@ref column_setup_example) also provides the physical
# setting for the reverse-mode export sensitivity example.

using Agate
using Agate: Onyx
using Agate.Introspection: tracer_groups
using Oceananigans
using Oceananigans.Units: day
using CairoMakie

include(pkgdir(Agate, "examples", "column_setup.jl"))
using .AgateColumn: GRID, NZ, DEPTH, Δz, Δt, YEAR, SINKING_SPEED,
                    seasonal_PAR, seasonal_diffusivity, make_column

# ## Seasonal light and mixing

# The prescribed mixed-layer depth produces stronger diffusivity near the
# surface during the mixing season. Irradiance varies with season and depth.
# Both forcing functions are evaluated at the column's physical coordinates.

times = 0:day:YEAR
depths = -DEPTH:Δz:0.0
irradiance = [seasonal_PAR(0, 0, z, t) for t in times, z in depths]
diffusivity = [seasonal_diffusivity(0, 0, z, t) for t in times, z in depths]

fig = Figure(; size=(900, 620))
ax = Axis(fig[1, 1]; xlabel="Time (days)", ylabel="Depth (m)", title="Irradiance")
heatmap!(ax, times ./ day, depths, irradiance)
ax = Axis(fig[2, 1]; xlabel="Time (days)", ylabel="Depth (m)", title="Vertical diffusivity")
heat = heatmap!(ax, times ./ day, depths, log10.(diffusivity))
Colorbar(fig[:, 2], heat; label="log₁₀(κ / m² s⁻¹)")
fig

# ## Ecosystem and physical model

# The size-structured ecosystem contains two phytoplankton and two
# zooplankton classes, dissolved nutrient and sinking detritus.
# Onyx sets the detritus sinking speed; `make_column` supplies the same initial
# concentrations, seasonal forcings, host model and timestepper used for
# sensitivity calculations.

bgc = Onyx.construct(; grid=GRID, sinking_tracers=(; D=SINKING_SPEED))
groups = tracer_groups(bgc)
model = make_column(bgc)
nothing #hide

# ## One-year simulation

# Save daily tracer profiles so that the resulting seasonal distributions can
# be inspected after the simulation.

filename = "N2P2ZD_column.jld2"
simulation = Simulation(model; Δt, stop_time=YEAR)
simulation.output_writers[:profiles] = JLD2Writer(
    model,
    model.tracers;
    filename,
    schedule=TimeInterval(day),
    overwrite_files=true,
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

    ax = Axis(
        fig[i, 1];
        title="$(tracer) concentration (mmol N m⁻³)",
        xlabel="Time (days)",
        ylabel="Depth (m)",
        limits=((0, YEAR / day), (-DEPTH, 0)),
    )
    heat = heatmap!(
        ax,
        saved_days,
        collect(z_nodes),
        Float32.(interior(timeseries[tracer], 1, 1, :, :)');
        rasterize=true,
    )
    Colorbar(fig[i, 2], heat)
end
save("N2P2ZD_column.png", fig)
fig
