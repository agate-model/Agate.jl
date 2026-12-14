# Exploratory GPU trajectory differentiation through Agate, OceanBioME, and Oceananigans.
# Uses ReactantState(), following Oceananigans' Enzyme/Reactant integration example.
using Adapt, Agate, CUDA, Enzyme, OceanBioME, Oceananigans, Reactant, Test
using Oceananigans.Fields: interior
using Oceananigans.Models: reset!

CUDA.functional() || error("CUDA GPU is unavailable")
Reactant.set_default_backend("gpu")

include("../reactant/growth.jl")

function endpoint!(rates, model)
    # Reactant traces the active parameter into the compiled Agate tendency.
    set_growth_rates!(model, rates)
    reset!(model)
    set!(model; N=1.0f0, P_1=0.1f0)
    for _ in 1:6
        time_step!(model, 300.0f0)
    end
    return sum(interior(model.tracers.P_1))
end

function endpoint_and_gradient!(rates, model)
    mode = Enzyme.set_strong_zero(Enzyme.ReverseWithPrimal)
    return Enzyme.gradient(mode, endpoint!, rates, model)
end

@testset "Reactant GPU: Agate / OceanBioME trajectory gradient" begin
    rate = 1.0f-5
    model = growth_column(ReactantState(), rate; wrapped=true)
    rates = Reactant.to_rarray(Float32[rate])
    @info "Compiling GPU host trajectory"
    compiled_endpoint = Reactant.@compile raise = true raise_first = true sync = true endpoint!(
        rates, model
    )
    @info "Compiling GPU host trajectory gradient"
    compiled_gradient = Reactant.@compile raise = true raise_first = true sync = true endpoint_and_gradient!(
        rates, model
    )

    value(x) = Float64(compiled_endpoint(Reactant.to_rarray(Float32[x]), model))
    finite_difference(h) = (value(rate + h) - value(rate - h)) / (2h)
    result = compiled_gradient(rates, model)
    ad = Float64(only(collect(result.derivs[1])))
    fd = finite_difference(1.0f-6)
    fd_half = finite_difference(5.0f-7)

    @info "GPU Oceananigans trajectory sensitivity" primal = Float64(result.val) ad fd fd_half
    @test ad > 0
    @test isapprox(fd, fd_half; rtol=2e-2)
    @test isapprox(ad, fd_half; rtol=2e-2)
end
