# Check the tutorial objectives against fresh CPU columns built from scientific inputs.
using Agate, Oceananigans, Reactant, Test
using Agate: Onyx
using Agate.Library.Allometry: AllometricParam, PowerLaw
using Agate.Runtime: active_parameters
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields
using Oceananigans.TimeSteppers: update_state!
using Oceananigans.Units: day, hour

include(pkgdir(Agate, "examples", "column_helpers.jl"))
using .ColumnExample: make_column
include(pkgdir(Agate, "examples", "forward_mode_ad_column.jl"))
include(pkgdir(Agate, "examples", "reverse_mode_ad_column.jl"))

function profiles_at_ratio(ratio, grid, sinking_speed, settings)
    bgc = Onyx.construct(;
        grid,
        sinking_tracers=(; D=sinking_speed),
        parameters=(; optimum_predator_prey_ratio=(; Z_1=ratio)),
    )
    return phytoplankton_profiles!(make_column(bgc, grid), settings)
end

function export_at_inputs(input_values, grid, settings)
    (
        growth_prefactor,
        growth_exponent,
        predation_prefactor,
        predation_exponent,
        remineralization,
    ) = input_values
    bgc = Onyx.construct(;
        grid,
        sinking_tracers=(; D=settings.sinking_speed),
        parameters=(;
            maximum_growth_rate=AllometricParam(
                PowerLaw(); prefactor=growth_prefactor, exponent=growth_exponent
            ),
            maximum_predation_rate=AllometricParam(
                PowerLaw(); prefactor=predation_prefactor, exponent=predation_exponent
            ),
            detritus_remineralization=remineralization,
        ),
    )
    # Independently sum one flux per completed step, without the simulation callback.
    model = make_column(bgc, grid)
    set!(model; settings.initial_tracers...)
    total = 0.0
    for _ in 1:settings.nsteps
        time_step!(model, settings.Δt)
        detritus = model.tracers.D[1, 1, settings.export_index]
        total += settings.Δt * settings.sinking_speed * detritus
    end
    return total
end

@testset "Annual Onyx column" begin
    grid_options = (; size=20, z=(-200, 0), topology=(Flat, Flat, Bounded))
    grid = RectilinearGrid(; grid_options...)
    sinking_speed = 2 / day
    bgc = Onyx.construct(; grid, sinking_tracers=(; D=sinking_speed))
    initial_tracers = (; N=7.0, P_1=0.01, P_2=0.02, Z_1=0.03, Z_2=0.03, D=0.01)
    settings = (; Δt=hour, nsteps=round(Int, 365day / hour), initial_tracers)

    @testset "Seasonal light and mixing" begin
        model = make_column(bgc, grid)
        PAR = biogeochemical_auxiliary_fields(model.biogeochemistry).PAR
        κ = model.closure.κ.D
        seasons = ((0.0, 2, -140), (365day / 2, 122, -15), (365day, 2, -140))
        for (time, surface, depth) in seasons
            model.clock.time = time
            update_state!(model)
            # The top cell centre is 5 m below the surface.
            @test PAR[1, 1, grid.Nz] ≈ surface * exp(-0.05 * 5)
            # Diffusivity is halfway between its limits at the mixed-layer depth.
            @test κ(depth, time) ≈ 2.6e-3
            @test κ(depth + 10, time) > κ(depth - 10, time)
        end
    end

    @testset "Phytoplankton profiles" begin
        active = active_parameters(bgc; optimum_predator_prey_ratio=(:Z_1,))
        model, inputs, parameter_map = prepare_column(bgc, active, grid_options)
        compiled = Reactant.@compile raise = true raise_first = true sync = true forward_profiles(
            model, inputs, parameter_map, settings
        )
        profiles, sensitivity = compiled(model, inputs, parameter_map, settings)
        x = active.values
        at_ratio(y) = profiles_at_ratio(only(y), grid, sinking_speed, settings)
        @test Array(profiles) ≈ at_ratio(x) rtol = 1e-8 atol = 1e-10
        fd = central_difference(at_ratio, x, 1, 5e-5 * only(x))
        tangent = Array(sensitivity)
        for k in axes(tangent, 3)
            @test tangent[:, :, k] ≈ fd[:, :, k] rtol = 1e-3 atol = 1e-9
        end
    end

    @testset "Cumulative export at 100 m" begin
        active = active_parameters(
            bgc;
            maximum_growth_rate=(; prefactor=true, exponent=true),
            maximum_predation_rate=(; prefactor=true, exponent=true),
            detritus_remineralization=true,
        )
        export_settings = (; settings..., sinking_speed, export_index=11)
        model, inputs, parameter_map = prepare_column(bgc, active, grid_options)
        compiled = Reactant.@compile raise = true raise_first = true sync = true export_gradient(
            model, inputs, parameter_map, export_settings
        )
        total, gradient = compiled(model, inputs, parameter_map, export_settings)
        x = active.values
        at_inputs(y) = export_at_inputs(y, grid, export_settings)
        @test Float64(total) ≈ at_inputs(x) rtol = 1e-8
        elasticities = x .* Array(gradient) ./ Float64(total)
        @testset "$(active.labels[i])" for i in eachindex(x)
            fd = central_difference(at_inputs, x, i, 1e-6 * abs(x[i]))
            @test elasticities[i] ≈ x[i] * fd / Float64(total) rtol = 1e-3 atol = 1e-6
        end
    end
end
