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

include(joinpath(@__DIR__, "diagnostic_extension_helpers.jl"))
using .DiagnosticMetrics

@testset "Enzyme downstream diagnostic gradients" begin
    bgc = metric_model()
    names = Agate.Introspection.tracer_names(bgc)
    state = metric_state()
    u = [state[name] for name in names]
    index = findfirst(==(:P_1_carbon), names)
    function reverse_gradient(objective, inputs)
        gradient = zero(inputs)
        Enzyme.autodiff(
            Enzyme.set_runtime_activity(Enzyme.Reverse),
            Enzyme.Const(objective),
            Enzyme.Active,
            Enzyme.Duplicated(copy(inputs), gradient),
        )
        return gradient
    end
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
    base_bgc = runtime_npz_growth_fixture(; mu=mu0)

    active = Agate.Runtime.active_parameters(
        base_bgc;
        maximum_growth_rate=(:P_1,),
        detritus_remineralization=true,
        palatability_matrix=((:Z_1, :P_1),),
        assimilation_matrix=((:Z_1, :P_1),),
    )

    args = runtime_npz_args()

    function diagnostic(p)
        bgc_p = Agate.Runtime.parameterized(base_bgc, p; active_parameters=active)
        p_1 = bgc_p(Val(:P_1), args...)
        z_1 = bgc_p(Val(:Z_1), args...)
        d = bgc_p(Val(:D), args...)
        return p_1 + 0.5z_1 + 0.25d
    end

    p0 = copy(active.values)
    grad = zeros(length(p0))
    Enzyme.autodiff(
        Enzyme.set_runtime_activity(Enzyme.Reverse),
        Enzyme.Const(diagnostic),
        Enzyme.Active,
        Enzyme.Duplicated(p0, grad),
    )

    @test length(grad) == length(active)
    @test all(isfinite, grad)

    for i in eachindex(p0)
        δ = max(abs(p0[i]), 1.0) * 1e-6
        p_plus = copy(p0)
        p_minus = copy(p0)
        p_plus[i] += δ
        p_minus[i] -= δ
        fd = (diagnostic(p_plus) - diagnostic(p_minus)) / (2δ)
        @test isapprox(grad[i], fd; rtol=1e-4, atol=1e-10)
    end
end

@testset "Enzyme quota uptake tendency gradient" begin
    bgc = Agate.Construction.construct(quota_definition())
    active = Agate.Runtime.active_parameters(bgc; maximum_nitrogen_uptake=(:P_1,))
    args = quota_runtime_args()
    diagnostic(p) = Agate.Runtime.parameterized(bgc, p; active_parameters=active)(
        Val(:P_1_nitrogen), args...
    )
    gradient = zeros(length(active.values))
    Enzyme.autodiff(
        Enzyme.set_runtime_activity(Enzyme.Reverse),
        Enzyme.Const(diagnostic),
        Enzyme.Active,
        Enzyme.Duplicated(copy(active.values), gradient),
    )
    @test length(gradient) == 1 && isfinite(only(gradient)) && !iszero(only(gradient))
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
    initial_conditions = runtime_npz_test_state()

    for integrated in (false, true)
        bgc = if integrated
            runtime_npz_model(;
                plankton_pfts=(P=(P=[2.0],), Z=(Z=[20.0],)),
                parameters=(maximum_growth_rate=(P_1=0.7 / day,),),
            )
        else
            runtime_npz_growth_fixture()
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
        fd = map(eachindex(p0)) do i
            delta = max(abs(p0[i]), 1e-5) * 1e-3
            p_plus, p_minus = copy(p0), copy(p0)
            p_plus[i] += delta
            p_minus[i] -= delta
            return (endpoint(p_plus) - endpoint(p_minus)) / (2delta)
        end

        @test length(gradient) == length(p0) == 3 && all(isfinite, gradient)
        @test all(x -> !iszero(x), fd)
        @test all(isapprox.(gradient, fd; rtol=1e-2, atol=1e-6))

        # Check the reference derivative remains stable with a smaller perturbation.
        delta = max(abs(p0[1]), 1e-5) * 5e-4
        p_plus, p_minus = copy(p0), copy(p0)
        p_plus[1] += delta
        p_minus[1] -= delta
        fd_half = (endpoint(p_plus) - endpoint(p_minus)) / (2delta)
        @test isapprox(fd[1], fd_half; rtol=1e-2, atol=1e-6)
    end
end
