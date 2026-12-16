# # [BATS-like 1D column](@id bats_column_setup)
#
# This idealised water column reproduces two features of the seasonal cycle
# at the Bermuda Atlantic Time-series Study (BATS) site. In winter, mixing
# carries plankton deep into dim water. In summer, the mixed layer is shallow
# and surface light is strongest.
#
# [Onyx in a 1D column](@ref 1D_column_example) and the
# [forward-mode](@ref forward_mode_ad_column_example) and
# [reverse-mode](@ref reverse_mode_ad_column_example) differentiation examples
# all use the same `make_column` function. This page is generated from
# `examples/column_helpers.jl`, the file they load.
#
# ## The column grid
#
# All three examples use 20 cells, each 10 m thick. The two flat directions
# leave only the vertical coordinate `z`. The surface is at `z = 0` and
# the bottom at `z = -200` m.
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
# We use the [original BATS forcing from the MASTS ASM 2026 workshop](https://github.com/nanophyto/masts-asm-2026-modelling/blob/52bb41b3c239f5f916b4b35d01785e3d21475b11/oceanbiome/src/idealised_physics.jl#L11-L21)
# for surface light, mixed-layer depth and vertical diffusivity. The year
# begins in midwinter.
#
# Surface photosynthetically active radiation (PAR) rises from 2 W m⁻² in
# midwinter to 122 W m⁻² in midsummer. Below the surface, PAR decreases
# exponentially with depth. We use a constant attenuation coefficient of
# 0.05 m⁻¹, so 1% of surface PAR reaches a depth of `log(100) / 0.05` ≈ 92 m.
# At BATS, [Siegel et al. (1995, Table 1)](https://doi.org/10.1029/95JC00447)
# measured a mean depth of 94.3 m for this light level, with a standard
# deviation of 12.3 m.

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

# ## Estimating seasonal mixing from a physical model
#
# The [MASTS physics scripts](https://github.com/nanophyto/masts-asm-2026-modelling/tree/0175c4cda8fbee874bd394c462d1f5db92b053c3/physics)
# show how to run a NumericalEarth column with JRA-55 atmospheric forcing,
# diagnose the mixing depth from the simulated diffusivity and fit a seasonal
# cycle. The examples here use the prescribed curves above and can run
# without the physical simulation or its output files.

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
