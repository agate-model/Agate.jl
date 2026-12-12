# Device-side differentiation of Agate scientific formulations.
using Agate, CUDA, Enzyme, Test

# Use Agate's actual growth-rate and Smith-light scientific formulations.
@inline function biological_rate(mu, biomass, PAR)
    growth = Agate.Processes.process_rate(Agate.Processes.FactorizedGrowth(), biomass, mu)
    light = Agate.Processes.factor_value(Agate.Processes.Smith(), PAR, mu, 0.06f0)
    return growth * light
end

function rate_kernel!(rates, mu, biomass, PAR)
    i = CUDA.threadIdx().x
    if i <= length(rates)
        rates[i] = biological_rate(mu[i], biomass[i], PAR[i])
    end
    return nothing
end

function derivative_kernel!(derivatives, mu, biomass, PAR)
    i = CUDA.threadIdx().x
    if i <= length(derivatives)
        derivatives[i] = Enzyme.autodiff_deferred(
            Enzyme.Reverse,
            Enzyme.Const(biological_rate),
            Enzyme.Active,
            Enzyme.Active(mu[i]),
            Enzyme.Const(biomass[i]),
            Enzyme.Const(PAR[i]),
        )[1][1]
    end
    return nothing
end

@testset "CUDA Enzyme: Agate growth and light formulations" begin
    @test CUDA.functional()
    n = 64
    biomass = CuArray(collect(range(0.05f0, 0.2f0; length=n)))
    PAR = CuArray(collect(range(5.0f0, 15.0f0; length=n)))
    mu0 = 0.7f0

    function total_rate(mu)
        parameters = CUDA.fill(Float32(mu), n)
        rates = similar(parameters)
        CUDA.@sync CUDA.@cuda threads = n rate_kernel!(rates, parameters, biomass, PAR)
        return sum(Array(rates))
    end

    parameters = CUDA.fill(mu0, n)
    derivatives = similar(parameters)
    CUDA.@sync CUDA.@cuda threads = n derivative_kernel!(
        derivatives, parameters, biomass, PAR
    )
    ad = sum(Array(derivatives))
    finite_difference(h) = (total_rate(mu0 + h) - total_rate(mu0 - h)) / (2h)
    fd = finite_difference(0.004f0)
    fd_half = finite_difference(0.002f0)

    @info "Device differentiation of Agate scientific formulations" ad fd fd_half
    @test ad > 0
    @test isapprox(fd, fd_half; rtol=5e-3)
    @test isapprox(ad, fd; rtol=5e-3)
end
