# # [Recording diagnostics with OceanBioME](@id process_diagnostics_example)

# We use Onyx and an OceanBioME box model to examine the development of a
# plankton community and the rates that drive it.

using Agate
using Agate: Onyx
using Agate.Diagnostics
using Agate.Introspection: tracer_names
using OceanBioME
using OceanBioME: Biogeochemistry
using Oceananigans
using Oceananigans.Fields: ConstantField
using Oceananigans.Units: day, minutes
using CairoMakie

# ## Loading documentation helper functions

# The [documentation plotting helpers](@ref plotting_helpers) read the saved
# tracer time series used below.

include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: load_box_timeseries

# ## Set up the model

grid = BoxModelGrid()
bgc = Onyx.construct(; grid)
light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100.0))
model = BoxModel(; grid, biogeochemistry=Biogeochemistry(bgc; light_attenuation))
initial_conditions = (N=7.0, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05)
set!(model; initial_conditions...)

# ## Record diagnostic rates

# Select production and losses for each phytoplankton class. These computed
# fields are evaluated from the current model state when the output writer runs.
# Record them alongside the tracer concentrations every six hours.

outputs = biogeochemical_fields(model, (NPP, GrazingLoss, MortalityLoss); tracer=:P)
filename = "process_diagnostics.jld2"
simulation = Simulation(model; Δt=20minutes, stop_time=30day)
simulation.output_writers[:fields] = JLD2Writer(
    model,
    merge(model.fields, outputs);
    filename,
    schedule=TimeInterval(day / 4),
    overwrite_files=true,
)
run!(simulation)
nothing #hide

# ## Plot the results

# Read the tracer concentrations and diagnostic rates written during integration.
tracers = tracer_names(bgc)
times, results = load_box_timeseries(filename, tracers)
nothing #hide

# Onyx represents nitrogen, so NPP is the growth-based production proxy in
# nitrogen units. Plot community production and losses as positive magnitudes.

fig = Figure(; size=(1000, 700), fontsize=14)
pools = Axis(fig[1, 1]; title="Nutrient and detritus", ylabel="mmol N m^-3")
plankton = Axis(fig[1, 2]; title="Plankton", ylabel="mmol N m^-3")
for tracer in tracers
    ax = tracer in (:N, :D) ? pools : plankton
    lines!(ax, times / day, results[tracer]; label=string(tracer), linewidth=2)
end
axislegend(pools)
axislegend(plankton)

rates = Axis(
    fig[2, 1:2];
    title="Phytoplankton production and losses",
    xlabel="Time (days)",
    ylabel="mmol N m^-3 d^-1",
)
for (label, selector) in (
    ("Production (NPP proxy)", NPP), ("Grazing", GrazingLoss), ("Mortality", MortalityLoss)
)
    names = filter(
        name -> startswith(string(name), string(nameof(selector), "_")), keys(outputs)
    )
    total = sum(FieldTimeSeries(filename, string(name))[1, 1, 1, :] for name in names)
    lines!(rates, times / day, total .* day; label, linewidth=2)
end
axislegend(rates)

linkxaxes!(pools, plankton, rates)
save(joinpath(@__DIR__, "process_diagnostics.png"), fig)
fig
