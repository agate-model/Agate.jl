using Agate
using Test
using ForwardDiff

using Agate.Library.Allometry:
    AllometricParam,
    SplitPowerLaw,
    allometric_palatability_log_gaussian,
    allometric_palatability_unimodal,
    allometric_scaling_power,
    palatability_matrix_allometric_axes,
    resolve_param
using Agate.Library.Chemistry: free_metal_concentration, particle_scavenging
using Agate.Library.Nutrients:
    frank_tnorm,
    wroblewski1977_limitation,
    liebig_minimum,
    linear_uptake,
    monod_limitation,
    normalized_droop_limitation,
    parker1993_limitation,
    quota_uptake_regulation
using Agate.Library.Light:
    exponential_light_limitation,
    geider_chlorophyll_synthesis,
    geider_light_response,
    geider_target_chlorophyll_ratio,
    linear_light_inhibition,
    linear_light_saturation,
    smith_light_limitation
using Agate.Library.Predation: holling_type_ii

@testset "Library" begin
    @test holling_type_ii(1.0, 1.0) == 0.5
    @test exponential_light_limitation(33.0, 33.0) ≈ 1 - exp(-1)
    @test linear_light_saturation(0.0, 10.0) == 0
    @test linear_light_saturation(5.0, 10.0) == 0.5
    @test linear_light_saturation(15.0f0, 10.0f0) === 1.0f0
    @test linear_light_inhibition(0.0, 10.0) == 1
    @test linear_light_inhibition(10.0, 10.0) == 0
    @test linear_light_inhibition(15.0, 10.0) == 0
    @test linear_light_inhibition(15.0f0, 0.0f0) === 1.0f0
    @test wroblewski1977_limitation(1.0, 2.0, 1.0, 0.5) ≈ 0.5 * exp(-1)
    pooled = wroblewski1977_limitation((1.0, 2.0, 0.0), 2.0, 1.0, 0.5)
    @test all(isapprox.(pooled, (0.25, 0.5, 0.0) .* exp(-1)))
    @test wroblewski1977_limitation((0.0f0, 0.0f0), 1.0f0, 0.0f0, 1.0f0) === (0.0f0, 0.0f0)
end

@testset "Allometry accepts realized diameter tuples" begin
    diameters = (1.0, 2.0)
    matrix(protection; kwargs...) = palatability_matrix_allometric_axes(
        Float64,
        diameters;
        optimum_predator_prey_ratio=[0.0, 2.0],
        specificity=[0.0, 1.0],
        protection,
        consumer_indices=(2,),
        prey_indices=(1, 2),
        kwargs...,
    )
    unprotected(prey, predator; protection, kwargs...) =
        allometric_palatability_unimodal(prey, predator; kwargs...)
    @test_throws ArgumentError matrix([0.0, 0.0]; consumer_indices=(true,))
    @test matrix([0.0, 0.0]) == [1.0 0.5]
    @test matrix([0.25, 0.5]) == [0.75 0.25]
    @test matrix([0.25, 0.5]; palatability_rule=unprotected) == [1.0 0.5]
end

@testset "Log-Gaussian palatability" begin
    preference(ratio, specificity; kwargs...) = allometric_palatability_log_gaussian(
        one(ratio),
        ratio;
        optimum_predator_prey_ratio=oftype(ratio, 10),
        specificity,
        kwargs...,
    )
    @test preference(10.0f0, 0.5f0; protection=0.25f0) === 0.75f0
    @test preference(5.0, 0.5) ≈ preference(20.0, 0.5) ≈ exp(-0.5 * log(8)^2)
    @test preference(10.0, 0.5; protection=0.75, minimum_palatability=0.25) == 0.25
    @test iszero(preference(10.0, 0.5; protection=0.75, minimum_palatability=0.26))
    @test iszero(preference(prevfloat(5.0), 0.0; minimum_diameter_ratio=5))
    @test preference(5.0, 0.0; maximum_palatability=0.1, minimum_diameter_ratio=5) == 0.1
    @test ForwardDiff.derivative(β -> preference(20.0, β), 0.0) ≈ -log(8)^2
end

@testset "Split power-law allometry" begin
    law = SplitPowerLaw()
    c = (prefactor=1.2066, breakpoint=3.0, small_exponent=0.28, large_exponent=-0.15)
    at_break = allometric_scaling_power(c.prefactor, c.small_exponent, c.breakpoint)
    @test law(c, 1.2) ≈ allometric_scaling_power(c.prefactor, c.small_exponent, 1.2)
    @test law(c, c.breakpoint) ≈ at_break
    @test law(c, 6.0) ≈ at_break * (6 / c.breakpoint)^(3 * c.large_exponent)
    @test resolve_param(Float32, AllometricParam(law; c...), 6.0) isa Float32
    @test_throws ArgumentError law(merge(c, (breakpoint=0.0,)), 6.0)
end

@testset "Library scalar genericity" begin
    T = Float32

    @test Agate.Library.Allometry.allometric_scaling_power(T(1), T(-0.1), T(2)) isa T
    @test linear_uptake(T(3), T(2)) === T(6)
    @test linear_uptake(T(-1), T(2)) === zero(T)
    @test Agate.Library.Nutrients.monod_limitation(T(1), T(0.5)) isa T
    @test wroblewski1977_limitation(T(1), T(0.5), T(0.5), T(2)) isa T
    @test parker1993_limitation(T(1), T(0.5), T(0.5), T(0.25)) isa T
    @test frank_tnorm(T(0.2), T(0.4)) isa T
    @test frank_tnorm(T(0.2), T(0.4); sharpness=50.0) isa T
    @test smith_light_limitation(T(50), T(0.1), T(1)) isa T
    @test exponential_light_limitation(T(50), T(33)) isa T
    @test Agate.Library.Mortality.linear_loss(T(1), T(0.1)) isa T
    @test Agate.Library.Predation.holling_type_ii(T(1), T(0.5)) isa T
    @test Agate.Library.Remineralization.linear_remineralization(T(1), T(0.1)) isa T
    @test Agate.Library.Temperature.q10_temperature_factor(T(10), T(2)) isa T
    @test Agate.Library.Temperature.q10_temperature_factor(T(30), T(2), T(20)) == T(2)
    geider_response = geider_light_response(T(100), T(2e-6), T(2e-5), T(0.02))
    @test geider_response isa T
end

@testset "Float32 light responses" begin
    for light in (1.0f-8, 1.0f0, 20.0f0)
        transmission = exp(-BigFloat(light))
        for response in (
            x -> exponential_light_limitation(x, 1.0f0),
            x -> geider_light_response(x, 1.0f0, 1.0f0, 1.0f0),
        )
            @test response(light) ≈ 1 - transmission rtol = 4eps(Float32)
            slope = ForwardDiff.derivative(response, light)
            @test slope ≈ transmission rtol = 4eps(Float32)
        end
    end
    @test geider_light_response(1.0f-8, 1.0f0, 0.0f0, 1.0f0) === 0.0f0
end

@testset "Geider photoacclimation" begin
    target(light, capacity) = geider_target_chlorophyll_ratio(light, capacity, 0.1, 0.5)
    @test target(4.0, 1.0) == 0.25
    @test target(0.0, 1.0) == 0.5
    @test target(40.0, 1.0) == target(0.0, 0.0) == 0.1

    function synthesis(light, capacity, ratio; carbon=2.0)
        specific = capacity * geider_light_response(light, 1.0, capacity, ratio)
        return geider_chlorophyll_synthesis(
            carbon,
            carbon * specific,
            specific,
            light;
            current_ratio=ratio,
            target_ratio=target(light, capacity),
            maximum_ratio=0.5,
            acclimation_rate=0.2,
        )
    end
    @test synthesis(4.0, 1.0, 0.125) ≈ (1 - exp(-0.5))^2 + 0.05
    @test synthesis(4.0, 1.0, 0.5; carbon=0.0) == 0.0
    @test synthesis(0.0, 1.0, 0.25) ≈ 0.1
    @test synthesis(4.0, 0.0, 0.25) ≈ -0.06

    # A zero target suppresses synthesis while existing pigment can still relax.
    target_ratio = geider_target_chlorophyll_ratio(1.0f0, 0.0f0, 0.0f0, 0.5f0)
    @test target_ratio === 0.0f0
    @test geider_chlorophyll_synthesis(
        1.0f0,
        0.0f0,
        0.0f0,
        1.0f0;
        current_ratio=0.25f0,
        target_ratio,
        maximum_ratio=0.5f0,
        acclimation_rate=0.5f0,
    ) === -0.125f0
end

@testset "Frank t-norm" begin
    @test frank_tnorm(0.5, 1.0) ≈ 0.5
    @test frank_tnorm(0.0, 0.5) ≈ 0.0
    @test iszero(frank_tnorm(0.0f0, 0.6f0; sharpness=10.0f0))
    @test frank_tnorm(1.0, 1.0) ≈ 1.0
    @test frank_tnorm(0.2, 0.8) ≈ frank_tnorm(0.8, 0.2)
    @test frank_tnorm((0.2, 1.0, 0.8)) ≈ frank_tnorm(0.2, 0.8)
    @test isnan(frank_tnorm(NaN, 0.5))

    low_sharpness = frank_tnorm(0.5, 0.5; sharpness=25)
    high_sharpness = frank_tnorm(0.5, 0.5; sharpness=100)
    @test low_sharpness < high_sharpness < liebig_minimum(0.5, 0.5)

    s = 5.0
    q = exp(-s)
    expected = log(1 + ((q^0.3 - 1) * (q^0.7 - 1)) / (q - 1)) / log(q)
    response_at(s) = frank_tnorm(0.3, 0.7; sharpness=s)
    @test response_at(s) ≈ expected
    h = 1e-4
    @test ForwardDiff.derivative(response_at, s) ≈
        (response_at(s + h) - response_at(s - h)) / (2h)

    gradient = ForwardDiff.gradient(x -> frank_tnorm(x[1], x[2]), [0.5, 0.5])
    @test all(isfinite, gradient)
    @test gradient[1] ≈ gradient[2]

    # Evaluate the defining formula and its first partial on the rounded inputs.
    for (a, b, sharpness) in (
        (0.3f0, 0.7f0, 1.0f-8),
        (0.3f0, 0.7f0, 1.0f-4),
        (1.0f-10, 1.0f-10, 1.0f-20),
        (1.0f-21, 1.0f-21, 5.0f-4),
        (1.0f-5, 2.0f-5, 1.0f0),
        (0.3f0, 0.31f0, 100.0f0),
    )
        q = exp(-BigFloat(sharpness))
        qa = q^BigFloat(a)
        ratio = (q^BigFloat(b) - 1) / (q - 1)
        argument = 1 + (qa - 1) * ratio
        response(x) = frank_tnorm(x, b; sharpness)
        @test response(a) isa Float32
        @test response(a) ≈ Float32(log(argument) / log(q)) rtol = 8eps(Float32)
        slope = qa * ratio / argument
        @test ForwardDiff.derivative(response, a) ≈ slope rtol = 8eps(Float32)
        @test iszero(response(0.0f0))
        @test response(1.0f0) == b
    end
end

@testset "Droop quota kernels" begin
    qmin, qmax = 0.1, 0.2
    reference = 1.0

    @test normalized_droop_limitation(0.05, reference, qmin, qmax) == 0.0
    @test normalized_droop_limitation(qmin, reference, qmin, qmax) == 0.0
    @test normalized_droop_limitation(qmax, reference, qmin, qmax) == 1.0
    @test normalized_droop_limitation(0.3, reference, qmin, qmax) == 1.0
    @test normalized_droop_limitation(0.15, reference, qmin, qmax) ≈ 2 / 3
    @test normalized_droop_limitation(0.0, 0.0, qmin, qmax) == 0.0

    @test quota_uptake_regulation(0.05, reference, qmin, qmax, 2.0) == 1.0
    @test quota_uptake_regulation(qmin, reference, qmin, qmax, 2.0) == 1.0
    @test quota_uptake_regulation(qmax, reference, qmin, qmax, 2.0) == 0.0
    @test quota_uptake_regulation(0.3, reference, qmin, qmax, 2.0) == 0.0
    @test quota_uptake_regulation(0.15, reference, qmin, qmax, 2.0) ≈ 0.75
    @test quota_uptake_regulation(0.0, 0.0, qmin, qmax, 2.0) == 0.0

    @test 0.0 <= normalized_droop_limitation(0.15, reference, qmin, qmax) <= 1.0
    @test 0.0 <= quota_uptake_regulation(0.15, reference, qmin, qmax, 2.0) <= 1.0
    derivative = ForwardDiff.derivative(
        internal -> normalized_droop_limitation(internal, reference, qmin, qmax), 0.15
    )
    @test 0 < derivative < Inf

    T = Float32
    @test normalized_droop_limitation(T(0.15), one(T), T(qmin), T(qmax)) isa T
    @test quota_uptake_regulation(T(0.15), one(T), T(qmin), T(qmax), T(2)) isa T
end

@testset "Parker1993 nutrient limitation" begin
    f(N, A) = parker1993_limitation(N, A, 0.5, 0.25)
    @test f(0.5, 0.25) ≈ 0.25
    @test f(0.5, 0.0) ≈ 0.5
    @test f(0.0, 0.25) == 0.0

    for (N, A) in ((0.0, 0.0), (0.5, 0.25), (10.0, 0.0), (10.0, 10.0))
        @test 0 <= f(N, A) + monod_limitation(A, 0.25) <= 1 + 1e-14
    end

    @test ForwardDiff.derivative(A -> f(0.5, A), 0.25) ≈ -0.5
end

@testset "Metal binding and scavenging" begin
    for total in (1.0f-9, 1.0f0, 4.0f0)
        free = free_metal_concentration(total, 1.0f0, 2.0f0)
        @test free isa Float32
        @test free + 2free / (1 + 2free) ≈ total
    end
    @test free_metal_concentration(1.0, 2.0, 0.0) == 1.0
    @test iszero(free_metal_concentration(-1.0, 2.0, 1.0))
    @test iszero(particle_scavenging(1.0, -1.0, 0.5, 0.58))
end
