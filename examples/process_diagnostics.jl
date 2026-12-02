# # [Process diagnostics](@id process_diagnostics_example)

# We use Onyx to explore how phytoplankton growth, grazing and mortality shape
# the development of a plankton community in a well-mixed box.

using Onyx
using Agate.Diagnostics
using Agate.Introspection: tracer_names
using Agate.Runtime: ode_problem
using OrdinaryDiffEq: Tsit5, solve
using Oceananigans.Units: day
using CairoMakie

# ## Simulate the ecosystem

bgc = Onyx.construct()
state = (N=7.0, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05)
auxiliary = (PAR=100.0,)
tracers = tracer_names(bgc)
u0 = [state[name] for name in tracers]
solution = solve(ode_problem(bgc, u0, (0.0, 30day); auxiliary), Tsit5(); saveat=day / 4)

# ## Diagnose phytoplankton growth and losses

# Select the phytoplankton group (`:P`) to obtain the signed contributions of
# each process to phytoplankton biomass across its size classes.

growth = process_diagnostics(bgc, solution; process=Growth, tracer=:P, auxiliary)
grazing = process_diagnostics(bgc, solution; process=Grazing, tracer=:P, auxiliary)
mortality = process_diagnostics(bgc, solution; process=Mortality, tracer=:P, auxiliary)

# ## Plot the ecosystem trajectory and biological rates

# The upper panels show the tracer concentrations. The lower panel shows the
# contributions of growth, grazing and mortality to total phytoplankton biomass,
# summed across size classes and expressed per day.

fig = Figure(; size=(1000, 700), fontsize=14)

pools = Axis(fig[1, 1]; title="Nutrient and detritus", ylabel="mmol N m^-3")
plankton = Axis(fig[1, 2]; title="Plankton", ylabel="mmol N m^-3")

for (i, tracer) in enumerate(tracers)
    ax = tracer in (:N, :D) ? pools : plankton
    lines!(ax, solution.t ./ day, solution[i, :]; label=string(tracer), linewidth=2)
end

axislegend(pools)
axislegend(plankton)

rates = Axis(
    fig[2, 1:2];
    title="Phytoplankton growth and losses",
    xlabel="Time (days)",
    ylabel="mmol N m^-3 d^-1",
)

for (label, diagnostic) in
    (("Growth", growth), ("Grazing", grazing), ("Mortality", mortality))
    lines!(
        rates, diagnostic.times ./ day, sum.(diagnostic.values) .* day; label, linewidth=2
    )
end

hlines!(rates, [0.0]; color=:gray, linestyle=:dash)
axislegend(rates)
linkxaxes!(pools, plankton, rates)

save(joinpath(@__DIR__, "process_diagnostics.png"), fig)
fig
