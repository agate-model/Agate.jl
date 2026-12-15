using OceanBioME: PrescribedPhotosyntheticallyActiveRadiation
using Oceananigans.Fields: FunctionField
using Oceananigans.Units: day

function growth_trajectory!(model)
    start_growth!(model)
    return ntuple(6) do step
        step_growth!(model, step)
        return (; N=copy(interior(model.tracers.N)), P=copy(interior(model.tracers.P_1)))
    end
end

function active_trajectory!(rates, model)
    reset!(model)
    set_growth_rates!(model, rates)
    return growth_trajectory!(model)
end

function profiles(trajectory)
    return (; N=stack(s -> Array(s.N), trajectory), P=stack(s -> Array(s.P), trajectory))
end

@testset "Reactant growth trajectory" begin
    rate = 1.0f-5
    rates = (rate, 2rate)
    @testset "OceanBioME wrapper = $wrapped" for wrapped in (false, true)
        # Each reference uses a fresh ordinary model, without an active parameter buffer.
        reference = map(
            r -> profiles(growth_trajectory!(growth_column(CPU(), r; wrapped))), rates
        )
        @test last(reference[2].P) > last(reference[1].P) > 0.1f0

        model = growth_column(ReactantState(), rate; wrapped)
        inputs = Reactant.to_rarray([rate])
        simulate! = Reactant.@compile sync = true active_trajectory!(inputs, model)
        # Reuse the compiled model at a different rate, then recover the original trajectory.
        for i in (1, 2, 1)
            reset!(model.clock)
            actual = profiles(simulate!(Reactant.to_rarray([rates[i]]), model))
            @test actual.N ≈ reference[i].N rtol = 1.0f-5
            @test actual.P ≈ reference[i].P rtol = 1.0f-5
            @test Int(model.clock.iteration) == 6
            @test Float64(model.clock.time) == 1800.0
        end
    end
end

column_PAR(z) = 70.0f0 * exp(0.5f0 * z)

function light_and_sinking_column(arch, rate)
    grid = RectilinearGrid(arch, Float32; size=4, z=(-4, 0), topology=(Flat, Flat, Bounded))
    light = Agate.Processes.Light(Agate.Processes.ExponentialSaturation(); driver=:PAR)
    definition = np_growth_definition(
        rate;
        factors=(; light),
        factor_parameters=(; light_scale=Agate.Parameters.Parameter(30.0f0)),
    )
    bgc = growth_bgc(
        grid, definition; active_rate=false, sinking_tracers=(P_1=2.0f0 / day,)
    )
    PAR = FunctionField{Center,Center,Center}(column_PAR, grid)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR)
    return HydrostaticFreeSurfaceModel(
        grid;
        biogeochemistry=OceanBioME.Biogeochemistry(bgc; light_attenuation),
        free_surface=Oceananigans.Models.ExplicitFreeSurface(),
    )
end

@testset "Prescribed light and sinking" begin
    rate = 1.0f-5
    # Use fresh columns because reset! would write to the prescribed FunctionField.
    reference = profiles(growth_trajectory!(light_and_sinking_column(CPU(), rate)))
    model = light_and_sinking_column(ReactantState(), rate)
    actual = profiles(Reactant.@jit sync = true growth_trajectory!(model))
    @test actual.N ≈ reference.N rtol = 1.0f-5
    @test actual.P ≈ reference.P rtol = 1.0f-5
    # Stronger light near the surface increases uptake. Sinking exports nitrogen at the bottom.
    @test actual.N[1, 1, end, end] < actual.N[1, 1, 1, end]
    total_nitrogen = vec(sum(actual.N .+ actual.P; dims=(1, 2, 3)))
    @test all(diff(total_nitrogen) .< 0)
end
