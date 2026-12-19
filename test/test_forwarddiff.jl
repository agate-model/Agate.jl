using Agate
using Test
using ForwardDiff

using Oceananigans.Units: day

@testset "ForwardDiff through NPZD construction and active ODE parameters" begin
    mu = 0.7 / day
    state, auxiliary = npzd_state(), (PAR=100.0,)
    build(rate) =
        npzd_model(; scalar_type=typeof(rate), parameters=(maximum_growth_rate=[rate, mu],))
    bgc = build(mu)
    @test eltype(bgc.parameters.maximum_growth_rate) === Float64
    active = Agate.Runtime.active_parameters(bgc; maximum_growth_rate=(:P_1,))
    problem = Agate.Runtime.ode_problem(
        bgc, state, day; p=copy(active.values), active_parameters=active, auxiliary
    )
    index = Agate.Introspection.tracer_indices(bgc).P_1
    function active_tendency(rate)
        u = typeof(rate).(problem.u0)
        du = similar(u)
        problem.f(du, u, [rate], zero(rate))
        return du[index]
    end
    function rebuilt_tendency(rate)
        T = typeof(rate)
        return build(rate)(Val(:P_1), npzd_args(T)...)
    end

    # Only the Smith-limited growth term depends on this rate.
    light = 2e-6 * auxiliary.PAR
    expected = state.P_1 * state.N / (0.2 + state.N) * (light / hypot(mu, light))^3
    h = mu * 1e-6
    fd = (rebuilt_tendency(mu + h) - rebuilt_tendency(mu - h)) / (2h)
    @test fd ≈ expected rtol = 1e-6
    for tendency in (rebuilt_tendency, active_tendency)
        @test ForwardDiff.derivative(tendency, mu) ≈ expected
    end

    # Mixed Dual/Float64 named initial conditions retain the AD element type.
    function initial_tendency(n)
        named = (; state..., N=n)
        return initial_rhs(Agate.Runtime.ode_problem(bgc, named, day; auxiliary))[index]
    end
    nutrient_slope = 0.2 / (0.2 + state.N)^2
    @test ForwardDiff.derivative(initial_tendency, state.N) ≈
        state.P_1 * mu * light / hypot(mu, light) * nutrient_slope
end
