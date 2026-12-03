using Agate, Test, ForwardDiff
using Agate.Diagnostics: biogeochemical_diagnostics, biogeochemical_fields, diagnostic_terms
using Agate.Introspection: tracer_names
using Agate.Runtime: active_parameters, parameterized, ode_problem
using OceanBioME: BoxModel, BoxModelGrid, Biogeochemistry
using Oceananigans: set!, compute!
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode

isdefined(@__MODULE__, :DiagnosticMetrics) || include("diagnostic_extension_helpers.jl")
using .DiagnosticMetrics

@testset "Nonlinear, state and trait diagnostics" begin
    bgc = metric_model()
    state = metric_state()
    ratios, biomass, size = map(
        selector -> biogeochemical_diagnostics(bgc, selector),
        (FRatio, TotalBiomass, MeanSize),
    )
    expected_size = 2.0^(1 / 4) * 8.0^(3 / 4)
    for (selector, rates, expected) in (
        (FRatio, ratios, 2 / 3),
        (TotalBiomass, biomass, 4.0),
        (MeanSize, size, expected_size),
    )
        @test only(@inferred(rates(bgc, state, ()))) ≈ expected
        @test isbitstype(typeof(diagnostic_terms(bgc, selector)))
    end
    @test only(biomass(bgc, merge(state, (P_1_nitrogen=10.0, P_2_nitrogen=30.0)))) == 4.0
    absent = merge(
        state, (P_1_carbon=0.0, P_1_nitrogen=0.0, P_2_carbon=0.0, P_2_nitrogen=0.0)
    )
    @test only(biomass(bgc, absent)) == 0.0
    @test all(isnan, (only(ratios(bgc, absent)), only(size(bgc, absent))))
    @test isnan(only(ratios(bgc, merge(state, (NO3=0.0, NH4=0.0)))))
    active = active_parameters(bgc; maximum_no3=(:P_1,))
    objective(v) = only(ratios(parameterized(bgc, [v]; active_parameters=active), state))
    @test objective(0.4) ≈ 5 / 7
    @test ForwardDiff.derivative(objective, 0.2) ≈ 5 / 18
    @test ForwardDiff.derivative(
        x -> only(biomass(bgc, merge(state, (P_1_carbon=x,)))), 1.0
    ) == 1.0
    derivative = ForwardDiff.derivative(
        x -> only(size(bgc, merge(state, (P_1_carbon=x,)))), 1.0
    )
    @test derivative ≈ expected_size * 3(log(2) - log(8)) / 16
    for selector in (FRatio, TotalBiomass, MeanSize),
        options in ((tracer=:P,), (specific=true,), (normalize_by=:P_1_carbon,))

        @test_throws ArgumentError biogeochemical_diagnostics(bgc, selector; options...)
    end

    grid = BoxModelGrid()
    live = metric_model(; grid)
    model = BoxModel(; grid, biogeochemistry=Biogeochemistry(live))
    fields = biogeochemical_fields(model, (FRatio, TotalBiomass, MeanSize))
    rates = biogeochemical_diagnostics(live, (FRatio, TotalBiomass, MeanSize))
    for current in (state, merge(state, (P_1_carbon=4.0, P_1_nitrogen=0.4, NH4=0.5)))
        set!(model; current...)
        foreach(compute!, values(fields))
        @test all(
            fields[name][1, 1, 1] ≈ value for (name, value) in pairs(rates(live, current))
        )
    end

    u0 = [state[name] for name in tracer_names(bgc)]
    integrated = biogeochemical_diagnostics(bgc, (Uptake, FRatio, TotalBiomass, MeanSize))
    solution = solve(
        ode_problem(bgc, u0, (0.0, 1.0); diagnostics=integrated),
        Tsit5();
        abstol=1e-12,
        reltol=1e-10,
    )
    @test successful_retcode(solution)
    nitrate, ammonium, mean_ratio, integrated_biomass, integrated_size = solution.u[end][(length(u0) + 1):end]
    @test nitrate ≈ state.NO3 - solution.u[end][findfirst(==(:NO3), tracer_names(bgc))]
    @test ammonium ≈ state.NH4 - solution.u[end][findfirst(==(:NH4), tracer_names(bgc))]
    ratio_of_integrals = nitrate / (nitrate + ammonium)
    @test abs(ratio_of_integrals - mean_ratio) > 1e-5
    @test integrated_biomass ≈ 4.0
    @test integrated_size ≈ expected_size
end
