# Run in the docs environment or against a separately installed Agate revision.
using Agate
using CairoMakie
using Oceananigans: RectilinearGrid

helper = pkgdir(Agate, "examples", "plotting_helpers.jl")
isfile(helper) || error("Plotting helper not found in Agate: $helper")
include(helper)
using .AgateExamplePlots: plot_tracer_timeseries, plot_tracer_depth_time

x = [0.0, 1.0, 2.0]
reference = (P_1=[0.1, 0.2, 0.3], Z_1=[0.02, 0.03, 0.04])
modified = (P_1=[0.1, 0.25, 0.35], Z_1=[0.02, 0.02, 0.05])

grid = RectilinearGrid(; size=(1, 1, 2), extent=(1, 1, 20))
profiles = map(v -> hcat(v, v ./ 2), reference)
signed = map(v -> v .- 0.15, profiles)

figures = (
    plot_tracer_timeseries(x, reference),
    plot_tracer_timeseries(x, ["reference" => reference, "modified" => modified]),
    plot_tracer_depth_time(x, grid, profiles),
    plot_tracer_depth_time(x, grid, signed; colormap=:balance, symmetric=true),
)
mktempdir() do dir
    for (i, fig) in enumerate(figures)
        path = joinpath(dir, "plot_$(i).png")
        save(path, fig)
        @assert isfile(path) && filesize(path) > 0
    end
end

if get(ENV, "AGATE_EXPECT_INSTALLED", "false") == "true"
    @assert realpath(pkgdir(Agate)) != realpath(joinpath(@__DIR__, ".."))
end

println("Plotting helpers passed: ", helper)
