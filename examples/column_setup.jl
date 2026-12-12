# # [Idealised seasonal water column](@id column_setup_example)

# This 200 m column represents seasonal light and mixed-layer mixing in an
# idealised North Atlantic ecosystem. The same grid, forcings and initial
# conditions are used in the [water-column simulation](@ref 1D_column_example)
# and [reverse-mode sensitivity example](@ref reverse_mode_ad_column_example).
#
# Load the configuration from an Agate checkout:
#
# ```julia
# using Agate
# include(pkgdir(Agate, "examples", "column_setup.jl"))
# using .AgateColumn: GRID, SINKING_SPEED, make_column
# ```
#
# The `mixing=:constant` option provides a constant-diffusivity reference for
# comparing the effects of seasonal mixing.

module AgateColumn

using OceanBioME: Biogeochemistry, PrescribedPhotosyntheticallyActiveRadiation
using Oceananigans
using Oceananigans.Fields: FunctionField
using Oceananigans.Units: day, hour

export GRID, NZ, DEPTH, Δz, Δt, YEAR, SINKING_SPEED, EXPORT_INDEX,
       INITIAL_CONDITIONS, seasonal_PAR, seasonal_diffusivity, make_column

const NZ = 20
const DEPTH = 200.0
const Δz = DEPTH / NZ
const GRID = RectilinearGrid(; size=(1, 1, NZ), extent=(20, 20, DEPTH))
const Δt = hour
const YEAR = 365day
const SINKING_SPEED = 2 / day
const EXPORT_INDEX = NZ ÷ 2 + 1 # Cell above the 100 m interface.

const INITIAL_CONDITIONS = (;
    N=7.0,
    P_1=0.01,
    P_2=0.02,
    Z_1=0.03,
    Z_2=0.03,
    D=0.01,
)

# ## Seasonal forcing

# Prescribed irradiance decreases exponentially with depth and follows an
# annual surface-light cycle.
@inline function seasonal_PAR(x, y, z, t)
    PAR_surface =
        60 * (1 - cos((t + 15day) * 2π / YEAR)) /
        (1 + 0.2 * exp(-((mod(t, YEAR) - 200day) / (50day))^2)) + 2
    return PAR_surface * exp(0.2z)
end

# A seasonal mixed-layer-depth profile controls vertical turbulent mixing.
@inline function mixed_layer_window(t)
    within_year = ifelse(50day < t < YEAR, 1.0, 0.0)
    return within_year /
           (1 + exp(-(t - 100day) / (5day))) /
           (1 + exp((t - 330day) / (25day)))
end

@inline function mixed_layer_depth(t)
    phase = mod(t, YEAR)
    return -(
        10 + 340 * (
            1 - mixed_layer_window(YEAR - eps(YEAR)) * exp(-phase / (25day)) -
            mixed_layer_window(phase)
        )
    )
end

@inline seasonal_diffusivity(x, y, z, t) =
    1e-4 + 1e-2 * (1 + tanh((z - mixed_layer_depth(t)) / 10)) / 2

# ## Oceananigans model

# Both examples use the same hydrostatic host and Quasi-Adams–Bashforth time
# stepping. The seasonal diffusivity is treated implicitly in the vertical,
# permitting hourly steps during periods of strong mixed-layer mixing.
function make_column(bgc; mixing=:seasonal)
    closure = if mixing === :seasonal
        ScalarDiffusivity(
            VerticallyImplicitTimeDiscretization();
            ν=seasonal_diffusivity,
            κ=seasonal_diffusivity,
        )
    elseif mixing === :constant
        ScalarDiffusivity(; ν=1e-4, κ=1e-4)
    else
        throw(ArgumentError("mixing must be :seasonal or :constant"))
    end

    clock = Clock(; time=zero(GRID))
    PAR = FunctionField{Center,Center,Center}(seasonal_PAR, GRID; clock)
    biology = Biogeochemistry(
        bgc; light_attenuation=PrescribedPhotosyntheticallyActiveRadiation(PAR)
    )
    model = HydrostaticFreeSurfaceModel(
        GRID;
        clock,
        closure,
        biogeochemistry=biology,
        free_surface=Oceananigans.Models.ExplicitFreeSurface(),
        timestepper=:QuasiAdamsBashforth2,
    )
    set!(model; INITIAL_CONDITIONS...)
    return model
end

end # module AgateColumn
