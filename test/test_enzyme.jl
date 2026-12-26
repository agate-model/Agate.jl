using Agate
using Agate.Diagnostics: biogeochemical_diagnostics, NPP
using Enzyme
using Test
using ADTypes: AutoEnzyme
import DifferentiationInterface
import SciMLSensitivity
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: remake, successful_retcode

using Oceananigans.Units: day

include("gradient_helpers.jl")
include(joinpath(@__DIR__, "diagnostic_extension_helpers.jl"))
using .DiagnosticMetrics

@testset "Enzyme downstream diagnostic gradients" begin
    bgc = metric_model()
    names = Agate.Introspection.tracer_names(bgc)
    state = metric_state()
    u = [state[name] for name in names]
    index = findfirst(==(:P_1_carbon), names)
    size_rates = biogeochemical_diagnostics(bgc, MeanSize)
    size_objective = values -> only(size_rates(bgc, values, ()))
    @test reverse_gradient(size_objective, u)[index] ≈ sqrt(32.0) * 3(log(2) - log(8)) / 16
    rates = biogeochemical_diagnostics(bgc, FRatio)
    active = Agate.Runtime.active_parameters(bgc; maximum_no3=(:P_1,))
    objective =
        p -> only(
            rates(Agate.Runtime.parameterized(bgc, p; active_parameters=active), u, ())
        )
    @test only(reverse_gradient(objective, [0.2])) ≈ 5 / 18
end

@testset "Enzyme parameterized tendency gradients" begin
    mu0 = 0.7 / day
    base_bgc = npzd_growth_fixture(; mu=mu0)

    active = Agate.Runtime.active_parameters(
        base_bgc;
        maximum_growth_rate=(:P_1,),
        detritus_remineralization=true,
        palatability_matrix=((:Z_1, :P_1),),
        assimilation_matrix=((:Z_1, :P_1),),
    )

    args = npzd_args()

    function diagnostic(p)
        bgc_p = Agate.Runtime.parameterized(base_bgc, p; active_parameters=active)
        p_1 = bgc_p(Val(:P_1), args...)
        z_1 = bgc_p(Val(:Z_1), args...)
        d = bgc_p(Val(:D), args...)
        return p_1 + 0.5z_1 + 0.25d
    end

    p0 = active.values
    grad = reverse_gradient(diagnostic, p0)

    steps = max.(abs.(p0), 1.0) .* 1e-6
    fd = input_finite_difference(diagnostic, p0; steps)
    @test length(grad) == length(active)
    @test all(isfinite, grad)
    @test all(x -> !iszero(x), fd)
    @test all(isapprox.(grad, fd; rtol=1e-4, atol=1e-10))

    invalid = copy(p0)
    invalid[end] = 1.1
    @test_throws r"assimilation_matrix.*unit_interval" diagnostic(invalid)
    @test_throws r"assimilation_matrix.*unit_interval" reverse_gradient(diagnostic, invalid)
end

@testset "Retained growth gradients at zero capacity and under resource limitation" begin
    P, Parameter = Agate.Processes, Agate.Parameters.Parameter
    definition = np_growth_definition(
        0.0;
        rate_limit=P.GrowthRateLimit(P.Linear(); resource=:N, rate_basis=:retained),
        products=:N,
        factor_parameters=(
            product_fraction=Parameter(0.75),
            uptake_coefficient=Parameter(1.0),
            resource_yield=Parameter(0.5),
        ),
    )
    model = Agate.Construction.construct(definition)
    active = Agate.Runtime.active_parameters(
        model; maximum_growth_rate=(:P_1,), uptake_coefficient=true
    )
    problem = Agate.Runtime.ode_problem(
        model, (N=1.0, P_1=2.0), 1.0; p=active.values, active_parameters=active
    )
    index = Agate.Introspection.tracer_indices(model).P_1
    growth(p) = initial_rhs(problem, p)[index]
    # Retained production is 2 * min(0.25 * maximum_rate, 0.5 * uptake_coefficient).
    @test reverse_gradient(growth, active.values) ≈ [0.5, 0.0]
    @test reverse_gradient(growth, [8.0, 1.0]) ≈ [0.0, 1.0]
end

@testset "Enzyme quota uptake tendency gradient" begin
    bgc = Agate.Construction.construct(quota_definition())
    active = Agate.Runtime.active_parameters(bgc; maximum_nitrogen_uptake=(:P_1,))
    args = quota_runtime_args()
    diagnostic(p) = Agate.Runtime.parameterized(bgc, p; active_parameters=active)(
        Val(:P_1_nitrogen), args...
    )
    gradient = reverse_gradient(diagnostic, active.values)
    # Unit biomass, DIN = 1 and relative quota (0.1 - 0.05) / (0.2 - 0.05) = 1/3.
    @test only(gradient) ≈ (1 / 1.2) * (1 - (1 / 3)^2)
end

@testset "EnzymeVJP through a SciML ODE solve" begin
    # Keep the full multi-size model for the prognostic adjoint and use a
    # compact N-D-P-Z model for integrated NPP. Both exercise growth,
    # remineralization, and predator-prey palatability parameters.
    tspan = (0.0, day)
    sensealg = SciMLSensitivity.GaussAdjoint(; autojacvec=SciMLSensitivity.EnzymeVJP())
    backend = AutoEnzyme(;
        mode=Enzyme.set_runtime_activity(Enzyme.Reverse), function_annotation=Enzyme.Const
    )
    kwargs = (;
        abstol=1e-8,
        reltol=1e-8,
        saveat=tspan[end],
        save_start=false,
        save_end=true,
        save_everystep=false,
    )
    initial_conditions = npzd_state()

    for integrated in (false, true)
        bgc = if integrated
            npzd_model(;
                plankton_pfts=(P=(P=[2.0],), Z=(Z=[20.0],)),
                parameters=(maximum_growth_rate=(P_1=0.7 / day,),),
            )
        else
            npzd_growth_fixture()
        end
        tracers = Agate.Introspection.tracer_names(bgc)
        u0 = [initial_conditions[tracer] for tracer in tracers]
        active = Agate.Runtime.active_parameters(
            bgc;
            maximum_growth_rate=(:P_1,),
            detritus_remineralization=true,
            palatability_matrix=((:Z_1, :P_1),),
        )
        p0 = copy(active.values)
        diagnostics = integrated ? biogeochemical_diagnostics(bgc, NPP; tracer=:P_1) : ()
        output_index = integrated ? length(u0) + 1 : findfirst(==(:P_1), tracers)
        problem = Agate.Runtime.ode_problem(
            bgc,
            u0,
            tspan;
            p=p0,
            active_parameters=active,
            auxiliary=(; PAR=100.0),
            diagnostics,
        )
        @test length(problem.u0) == length(u0) + length(diagnostics)
        @test problem.u0[1:length(u0)] == u0
        @test all(iszero, problem.u0[(length(u0) + 1):end])

        function endpoint(p; sensealg=nothing)
            prob = remake(problem; p)
            if isnothing(sensealg)
                sol = solve(prob, Tsit5(); kwargs...)
                @assert successful_retcode(sol) "ODE solve failed: $(sol.retcode)"
                @assert last(sol.t) == tspan[end] "ODE did not reach the requested endpoint"
            else
                sol = solve(prob, Tsit5(); kwargs..., sensealg)
            end
            return Array(sol)[output_index, end]
        end

        gradient = DifferentiationInterface.gradient(
            p -> endpoint(p; sensealg), backend, copy(p0)
        )
        steps = max.(abs.(p0), 1e-5) .* 1e-3
        fd = input_finite_difference(endpoint, p0; steps)

        @test length(gradient) == length(p0) == 3 && all(isfinite, gradient)
        @test all(x -> !iszero(x), fd)
        @test all(isapprox.(gradient, fd; rtol=1e-2, atol=1e-6))

        # Check the reference derivative remains stable with a smaller perturbation.
        fd_half = central_difference(endpoint, p0, 1, steps[1] / 2)
        @test isapprox(fd[1], fd_half; rtol=1e-2, atol=1e-6)
    end
end
