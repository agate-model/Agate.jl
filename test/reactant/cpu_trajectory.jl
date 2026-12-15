# Reactant uses CUDA.jl to compile KernelAbstractions kernels even on CPU.
import CUDA
using Adapt, Agate, OceanBioME, Oceananigans, Reactant, Test
using Oceananigans.Fields: interior

include("growth.jl")

Reactant.set_default_backend("cpu")

function growth_trajectory!(model)
    start_growth!(model)
    return ntuple(6) do step
        step_growth!(model, step)
        return (; N=copy(interior(model.tracers.N)), P=copy(interior(model.tracers.P_1)))
    end
end

function active_trajectory!(rates, model)
    set_growth_rates!(model, rates)
    return growth_trajectory!(model)
end

function profiles(trajectory)
    return (; N=stack(s -> Array(s.N), trajectory), P=stack(s -> Array(s.P), trajectory))
end

@testset "Reactant CPU growth trajectory" begin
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
