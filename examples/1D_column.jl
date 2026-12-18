# # [Onyx in a 1D column](@id 1D_column_example)

# How do plankton concentrations change with depth over a year? We run
# Onyx in the [BATS-like 1D column](@ref bats_column_setup) and save daily
# profiles of all six tracers. The column starts in midwinter, when light
# is weakest and mixing reaches deepest.

using Agate
using Agate: Onyx
using Agate.Introspection: tracer_groups
using Oceananigans
using Oceananigans.Units: day, hour
using CairoMakie

include(pkgdir(Agate, "examples", "column_helpers.jl"))
using .ColumnExample: make_column
include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: plot_tracer_depth_time

# ## Ecosystem and physical model

# The size-structured ecosystem contains two phytoplankton and two
# zooplankton classes, dissolved nutrient and sinking detritus.
# We specify the sinking speed when constructing Onyx. `make_column`
# couples the ecosystem to seasonal light and vertical mixing.

grid = RectilinearGrid(; size=20, z=(-200, 0), topology=(Flat, Flat, Bounded))
bgc = Onyx.construct(; grid, sinking_tracers=(; D=2 / day))
groups = tracer_groups(bgc)
model = make_column(bgc, grid)
initial_tracers = (; N=7.0, P_1=0.01, P_2=0.02, Z_1=0.03, Z_2=0.03, D=0.01) # mmol N m⁻³
set!(model; initial_tracers...)
nothing #hide

# ## One-year simulation

# Save daily tracer profiles so that the resulting seasonal distributions can
# be inspected after the simulation.

stop_time = 365day
filename = "N2P2ZD_column.jld2"
simulation = Simulation(model; Δt=hour, stop_time)
simulation.output_writers[:profiles] = JLD2Writer(
    model,
    model.tracers;
    filename,
    schedule=TimeInterval(day),
    including=[:grid],
    overwrite_files=true,
)
run!(simulation)
nothing #hide

# ## Plankton and nutrient profiles

# Plot each tracer with a separate colour scale to reveal its depth–time
# structure. Detritus has a downward sinking velocity of 2 m per day.

tracers = (groups.plankton..., groups.nonplankton...)
timeseries = (;
    (tracer => FieldTimeSeries(filename, string(tracer)) for tracer in tracers)...
)
times = first(timeseries).times ./ day
concentrations = map(series -> permutedims(interior(series, 1, 1, :, :)), timeseries)

fig = plot_tracer_depth_time(times, grid, concentrations)
save("N2P2ZD_column.png", fig)
fig
