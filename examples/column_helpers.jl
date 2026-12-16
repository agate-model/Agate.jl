# # [Building the Onyx water column](@id onyx_column_setup)
#
# The [forward-mode](@ref forward_mode_ad_column_example) and
# [reverse-mode](@ref reverse_mode_ad_column_example) examples use the same
# physical column. Both load the `ColumnExample` module from
# `examples/column_helpers.jl`, the source of this page.
#
# ## The column grid
#
# Both examples use 20 cells, each 10 m thick. The two flat directions
# leave only the vertical coordinate `z`.
#
# We create the grid first because `Onyx.construct` uses it to build the
# sinking velocity field for detritus on the CPU. For differentiation we
# build a second grid with the same geometry on `ReactantState()`.
# `make_column(bgc, grid)` adds light and mixing to the supplied ecosystem
# on either grid.

module ColumnExample #src

using OceanBioME: Biogeochemistry, PrescribedPhotosyntheticallyActiveRadiation
using Oceananigans
using Oceananigans.Fields: FunctionField
using Oceananigans.Units: day

# ## Seasonal light and mixing
#
# We adapt the seasonal forcing from the [BATS-like column](@ref 1D_column_example).
# Surface light rises from 2 W m⁻² in midwinter to 122 W m⁻² in midsummer.
# Here the attenuation coefficient is 0.05 m⁻¹. Since `z` is negative below
# the surface, irradiance falls by a factor of `exp(-1)` every 20 m.

@inline column_PAR(z, t) = (2 + 60 * (1 - cos(2π * t / (365day)))) * exp(0.05z)
nothing #hide

# The mixed layer extends to 140 m in winter and 15 m in summer. A smooth
# transition over a 10 m scale connects the mixed-layer diffusivity of
# 5.1 × 10⁻³ m² s⁻¹ to the background value of 10⁻⁴ m² s⁻¹.

@inline mixed_layer_depth(t) = -(15 + 125 * (1 + cos(2π * t / (365day))) / 2)

@inline seasonal_diffusivity(z, t) =
    1e-4 + 5e-3 * (1 + tanh((z - mixed_layer_depth(t)) / 10)) / 2
nothing #hide

# Sample both profiles daily at the cell faces, from the seabed to the surface.
# The white curve marks the mixed-layer depth.

if abspath(PROGRAM_FILE) == @__FILE__ #src
    using CairoMakie

    times = 0:day:365day
    depths = -200:10:0
    irradiance = [column_PAR(z, t) for t in times, z in depths]
    diffusivity = [seasonal_diffusivity(z, t) for t in times, z in depths]

    fig = Figure(; size=(900, 620))
    ax = Axis(fig[1, 1]; xlabel="Time (days)", ylabel="Depth (m)", title="Irradiance")
    heat = heatmap!(ax, times ./ day, depths, irradiance)
    limits!(ax, 0, 365, -200, 0)
    Colorbar(fig[1, 2], heat; label="W m⁻²")
    ax = Axis(
        fig[2, 1]; xlabel="Time (days)", ylabel="Depth (m)", title="Vertical diffusivity"
    )
    heat = heatmap!(ax, times ./ day, depths, log10.(diffusivity))
    lines!(ax, times ./ day, mixed_layer_depth.(times); color=:white)
    limits!(ax, 0, 365, -200, 0)
    Colorbar(fig[2, 2], heat; label="log₁₀(κ / m² s⁻¹)")
    fig
end #src

# ## Couple the ecosystem to Oceananigans
#
# The light field and the model share a clock. OceanBioME updates the
# cell-centred PAR field before computing tracer tendencies. Storing the
# field keeps the seasonal calculation out of the tracer kernels compiled
# by Reactant. The same seasonal profile sets viscosity `ν` and tracer
# diffusivity `κ`. With hourly steps, the maximum explicit diffusion number
# `κΔt/Δz²` is 0.1836.

function make_column(bgc, grid)
    clock = Clock(grid)
    PAR = Field(FunctionField{Center,Center,Center}(column_PAR, grid; clock); compute=false)
    biology = Biogeochemistry(
        bgc; light_attenuation=PrescribedPhotosyntheticallyActiveRadiation(PAR)
    )
    closure = ScalarDiffusivity(; ν=seasonal_diffusivity, κ=seasonal_diffusivity)
    return HydrostaticFreeSurfaceModel(grid; clock, biogeochemistry=biology, closure)
end
nothing #hide

end #src
