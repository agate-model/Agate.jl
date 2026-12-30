using Agate.Diagnostics
using Agate.Integrations: construct_npd_plankton
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Agate.Runtime: prepare_ode_diagnostics
using OceanBioME:
    Biogeochemistry, BoxModel, BoxModelGrid, PrescribedPhotosyntheticallyActiveRadiation
using OceanBioME.Models.NutrientsPlanktonDetritusModels: LOBSTER
using Oceananigans:
    RectilinearGrid,
    NonhydrostaticModel,
    Simulation,
    JLD2Writer,
    FieldTimeSeries,
    TimeInterval,
    set!,
    run!,
    compute!,
    Clock,
    Center
using Oceananigans.Fields: ConstantField, Field, FunctionField, interior

@testset "Live spatial diagnostics and output" begin
    grid = RectilinearGrid(; size=(2, 2, 4), extent=(2, 2, 4))
    bgc = npzd_model(; grid)
    clock = Clock(; time=0.0)
    irradiance(x, y, z, t) = 10.0 + z + t
    par = FunctionField{Center,Center,Center}(irradiance, grid; clock)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(par)
    model = NonhydrostaticModel(
        grid; clock, biogeochemistry=Biogeochemistry(bgc; light_attenuation)
    )
    set!(model; npzd_state()...)
    set!(model; P_1=(x, y, z) -> 0.01 + 0.001x)

    outputs = biogeochemical_fields(model, (NPP, GrazingLoss); tracer=:P)
    @test Set(keys(outputs)) ==
        Set((:NPP_P_1, :NPP_P_2, :GrazingLoss_P_1, :GrazingLoss_P_2))
    specific = biogeochemical_fields(model, NPP; tracer=:P_1, specific=true)

    mktempdir() do dir
        filename = joinpath(dir, "rates.jld2")
        simulation = Simulation(model; Δt=5.0, stop_time=20.0, verbose=false)
        simulation.output_writers[:rates] = JLD2Writer(
            model,
            outputs;
            filename,
            array_type=Array{Float64},
            schedule=TimeInterval(20.0),
            overwrite_files=true,
        )
        run!(simulation)
        foreach(compute!, values(merge(outputs, specific)))
        # Compare the actual final live state against the existing local evaluator.
        tracers = required_biogeochemical_tracers(bgc)
        for (i, j, k) in ((1, 1, 1), (2, 2, 4))
            state = NamedTuple{tracers}(map(n -> model.tracers[n][i, j, k], tracers))
            auxiliary = (PAR=par[i, j, k],)
            rates = diagnostic_at(bgc, state, (NPP, GrazingLoss); tracer=:P, auxiliary)
            @test all(outputs[name][i, j, k] ≈ value for (name, value) in pairs(rates))
            @test specific.NPP_P_1_specific[i, j, k] * state.P_1 ≈ outputs.NPP_P_1[i, j, k]
        end
        for (name, field) in pairs(outputs)
            series = FieldTimeSeries(filename, string(name))
            @test series.times[end] ≈ 20.0
            @test Array(interior(series[length(series.times)])) ≈ Array(interior(field))
        end
    end
end

@testset "Live NPD diagnostics" begin
    grid = RectilinearGrid(; size=(1, 1, 4), extent=(1, 1, 4))
    plankton = construct_npd_plankton(TestNPDFamily(); plankton_pfts=(P=(P=[1.0],),), grid)
    runtime = plankton.runtime
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100.0))
    model = NonhydrostaticModel(
        grid; biogeochemistry=LOBSTER(grid; plankton, light_attenuation)
    )
    state = (NO₃=1.0, NH₄=0.1, DOM=0.5, P_1=1.0)
    set!(model; state..., T=30.0)
    state = merge(state, (solid_waste=0.0, dissolved_waste=0.0, inorganic_waste=0.0))
    auxiliary = (PAR=100.0, T=30.0)
    for (selector, tracer) in ((NPP, :P_1), (Tendency, :solid_waste), (Tendency, :P_1))
        field = only(biogeochemical_fields(model, selector; tracer))
        compute!(field)
        rates = biogeochemical_diagnostics(plankton, selector; tracer)
        expected = only(diagnostic_at(runtime, state, selector; tracer, auxiliary))
        @test only(rates(plankton, state; auxiliary)) ≈ expected
        @test only(rates(runtime, state; auxiliary)) ≈ expected
        @test all(isapprox.(Array(interior(field)), expected))
    end
    @test_throws "underlying Agate runtime" prepare_ode_diagnostics(
        plankton, biogeochemical_diagnostics(plankton, NPP)
    )
end

@testset "Live BoxModel diagnostics" begin
    grid = BoxModelGrid()
    bgc = npzd_model(; grid)
    clock = Clock(; time=0.0)
    irradiance(t) = 100.0 + t / 60
    shortwave = Field(FunctionField{Center,Center,Center}(irradiance, grid; clock))
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(0.5 * shortwave)
    model = BoxModel(; grid, clock, biogeochemistry=Biogeochemistry(bgc; light_attenuation))
    selectors = (NPP, GrazingLoss, Light)
    outputs = biogeochemical_fields(model, selectors; tracer=:P)
    rates = biogeochemical_diagnostics(bgc, selectors; tracer=:P)
    initial = npzd_state()
    for (t, state) in ((0.0, initial), (600.0, merge(initial, (P_1=0.02,))))
        clock.time = t
        set!(model; state...)
        foreach(field -> compute!(field, t), values(outputs))
        expected = rates(bgc, state; auxiliary=(PAR=0.5 * irradiance(t),), t)
        @test all(outputs[name][1, 1, 1] ≈ value for (name, value) in pairs(expected))
    end
end
