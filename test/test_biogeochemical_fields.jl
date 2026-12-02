using Agate.Diagnostics
using Agate.Construction: construct
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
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
    AveragedTimeInterval,
    set!,
    run!,
    compute!,
    CenterField,
    Clock,
    Center
using Oceananigans.Fields: ConstantField, FunctionField, interior

@testset "Live spatial diagnostics and output" begin
    grid = RectilinearGrid(; size=(2, 2, 4), extent=(2, 2, 4))
    bgc = runtime_npz_model(; grid)
    par = CenterField(grid)
    set!(par, (x, y, z) -> 100 + 10z)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(par)
    model = NonhydrostaticModel(
        grid; biogeochemistry=Biogeochemistry(bgc; light_attenuation)
    )
    set!(model; runtime_npz_test_state()...)
    set!(model; P_1=(x, y, z) -> 0.01 + 0.001x)

    outputs = biogeochemical_fields(model, (NPP, GrazingLoss); tracer=:P)
    @test Set(keys(outputs)) ==
        Set((:NPP_P_1, :NPP_P_2, :GrazingLoss_P_1, :GrazingLoss_P_2))
    specific = biogeochemical_fields(model, NPP; tracer=:P_1, specific=true)
    averaged = biogeochemical_fields(model, Light; tracer=:P_1)
    foreach(compute!, values(averaged))
    expected_light = Array(interior(only(averaged)))

    mktempdir() do dir
        filename = joinpath(dir, "rates.jld2")
        averages = joinpath(dir, "averages.jld2")
        simulation = Simulation(model; Δt=10.0, stop_time=20.0, verbose=false)
        simulation.output_writers[:rates] = JLD2Writer(
            model,
            outputs;
            filename,
            array_type=Array{Float64},
            schedule=TimeInterval(20.0),
            overwrite_files=true,
        )
        simulation.output_writers[:averages] = JLD2Writer(
            model,
            averaged;
            filename=averages,
            array_type=Array{Float64},
            schedule=AveragedTimeInterval(20.0),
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
        series = FieldTimeSeries(averages, string(only(keys(averaged))))
        @test series.times[end] ≈ 20.0
        @test Array(interior(series[length(series.times)])) ≈ expected_light
    end
end

@testset "Live NPD diagnostics" begin
    grid = RectilinearGrid(; size=(1, 1, 4), extent=(1, 1, 4))
    runtime = construct(npd_test_definition(); grid)
    plankton = Agate.Integrations.NPDPlankton(
        runtime;
        owned_components=(:P,),
        phytoplankton_components=(:P,),
        nutrient_tracers=(:NO₃, :NH₄),
        consumed_detritus=(:DOM,),
        dependencies=(:T,),
        settings=(carbon_ratio=6.56, chlorophyll_ratio=1.31),
    )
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
        expected = only(diagnostic_at(runtime, state, selector; tracer, auxiliary))
        @test all(isapprox.(Array(interior(field)), expected))
    end
end

@testset "Live BoxModel diagnostics" begin
    grid = BoxModelGrid()
    bgc = runtime_npz_model(; grid)
    clock = Clock(; time=0.0)
    irradiance(t) = 100.0 + t / 60
    par = FunctionField{Center,Center,Center}(irradiance, grid; clock)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(par)
    model = BoxModel(; grid, clock, biogeochemistry=Biogeochemistry(bgc; light_attenuation))
    set!(model; runtime_npz_test_state()...)
    outputs = biogeochemical_fields(model, (NPP, GrazingLoss); tracer=:P)
    names = required_biogeochemical_tracers(bgc)
    mktempdir() do dir
        filename = joinpath(dir, "diagnostics.jld2")
        simulation = Simulation(model; Δt=600.0, stop_time=1200.0, verbose=false)
        simulation.output_writers[:fields] = JLD2Writer(
            model,
            merge(model.fields, outputs);
            filename,
            array_type=Array{Float64},
            schedule=TimeInterval(600.0),
            overwrite_files=true,
        )
        run!(simulation)
        rates = biogeochemical_diagnostics(bgc, (NPP, GrazingLoss); tracer=:P)
        tracers = map(name -> FieldTimeSeries(filename, string(name)), names)
        times = first(tracers).times
        @test times == [0.0, 600.0, 1200.0]
        expected = map(eachindex(times)) do i
            state = map(series -> series[1, 1, 1, i], tracers)
            return rates(bgc, state; auxiliary=(PAR=irradiance(times[i]),), t=times[i])
        end
        for name in keys(rates)
            series = FieldTimeSeries(filename, string(name))
            @test series.times == times
            @test series[1, 1, 1, :] ≈ getproperty.(expected, name)
        end
    end
end
