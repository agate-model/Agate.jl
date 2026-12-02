using Agate.Diagnostics
using Agate.Runtime: active_parameters, ode_problem, parameterized
using ForwardDiff
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode

@testset "Process diagnostics" begin
    selectors = (
        :Growth, :Grazing, :Mortality, :Consumption, :NutrientUptake, :Remineralization
    )
    @test all(in(names(Agate.Diagnostics)), selectors)
    @test all(
        name -> getproperty(Agate.Diagnostics, name) === getproperty(Agate.Processes, name),
        selectors,
    )

    bgc = runtime_npz_model()
    state = runtime_npz_test_state()
    auxiliary = (PAR=100.0,)
    params = bgc.parameters
    history = (t=[0.0, 1.0], u=[state, merge(state, (P_1=0.0,))])
    for (kind, name) in (
        (Growth, :growth_P),
        (Grazing, :grazing_Z_on_P),
        (Remineralization, :remineralization),
    )
        @test biogeochemical_diagnostics(bgc, history, kind; auxiliary) ==
            biogeochemical_diagnostics(bgc, history, name; auxiliary)
    end
    @test biogeochemical_diagnostics(
        bgc, history, (Growth, :remineralization); auxiliary
    ) == biogeochemical_diagnostics(
        bgc, history, (:growth_P, :remineralization); auxiliary
    )
    @test diagnostic_at(bgc, state, Tendency; tracer=(:P, :P_1), auxiliary) ==
        diagnostic_at(bgc, state, Tendency; tracer=:P, auxiliary)

    # The raw process output is always a tracer-indexed tendency, including
    # when no tracer filter is specified.
    tendency = diagnostic_at(bgc, state, Tendency; auxiliary)
    expected = model_tendencies(bgc, runtime_npz_args())
    @test Set(keys(tendency)) == Set(keys(expected))
    @test all(
        isapprox(tendency[name], value; atol=1e-18, rtol=1e-12) for
        (name, value) in pairs(expected)
    )
    growth = diagnostic_at(bgc, state, Growth; auxiliary)
    @test growth.N < 0 && growth.P_1 > 0
    @test diagnostic_at(bgc, state, Growth; tracer=:P_1, auxiliary) == (P_1=growth.P_1,)
    @test diagnostic_at(bgc, state, Remineralization; auxiliary).D ≈
        -state.D * params.detritus_remineralization

    mu, alpha, half = params.maximum_growth_rate[1],
    params.alpha[1],
    params.nutrient_half_saturation[1]
    function growth_factor(mu, N, PAR)
        light = alpha * PAR
        return mu * light / sqrt(mu^2 + light^2) * N / (half + N)
    end
    expected_growth = growth_factor(mu, state.N, auxiliary.PAR)
    npp = biogeochemical_diagnostics(bgc, history, NPP; tracer=:P_1, auxiliary)
    @test npp.keys == (:P_1,)
    @test only.(npp.values) ≈ [expected_growth * state.P_1, 0.0]
    specific_npp = biogeochemical_diagnostics(
        bgc, history, NPP; tracer=:P_1, specific=true, auxiliary
    )
    @test only.(specific_npp.values) ≈ fill(expected_growth, 2)
    absent = last(history.u)
    consumer_absent = merge(state, (Z_1=0.0,))
    function specific_ingestion(s, j, k)
        food = sum(params.palatability_matrix[j, l] * s[Symbol("P_$l")] for l in 1:2)
        return params.maximum_predation_rate[j] * params.palatability_matrix[j, k] /
               (params.holling_half_saturation[j] + food)
    end
    grazing_history = (t=[0.0, 1.0, 2.0], u=[state, absent, consumer_absent])
    for (selector, tracer, expected) in (
        (
            GrazingLoss,
            :P_1,
            s -> sum(specific_ingestion(s, j, 1) * s[Symbol("Z_$j")] for j in 1:2),
        ),
        (
            GrazingGain,
            :Z_1,
            s -> sum(
                params.assimilation_matrix[1, k] *
                specific_ingestion(s, 1, k) *
                s[Symbol("P_$k")] for k in 1:2
            ),
        ),
    )
        absolute = biogeochemical_diagnostics(
            bgc, grazing_history, selector; tracer, auxiliary
        )
        specific_rate = biogeochemical_diagnostics(
            bgc, grazing_history, selector; tracer, specific=true, auxiliary
        )
        @test only.(specific_rate.values) ≈ expected.(grazing_history.u)
        @test only.(absolute.values) ≈ [expected(s) * s[tracer] for s in grazing_history.u]
    end
    for (selector, expected) in (
        (Light, alpha * auxiliary.PAR / sqrt(mu^2 + (alpha * auxiliary.PAR)^2)),
        (NutrientResponse, state.N / (half + state.N)),
    )
        factor = biogeochemical_diagnostics(bgc, history, selector; tracer=:P_1, auxiliary)
        @test only.(factor.values) ≈ fill(expected, 2)
    end
    @test biogeochemical_diagnostics(bgc, history, NPP; tracer=:P, auxiliary) ==
        biogeochemical_diagnostics(bgc, history, NPP; tracer=(:P_1, :P_2), auxiliary)
    @test_throws ArgumentError biogeochemical_diagnostics(
        bgc, history, Photosynthesis; auxiliary
    )
    @test_throws ArgumentError biogeochemical_diagnostics(
        bgc, history, Grazing; specific=true, auxiliary
    )

    @test_throws ArgumentError biogeochemical_diagnostics(
        bgc, history, :not_a_process; auxiliary
    )
    @test_throws ArgumentError biogeochemical_diagnostics(
        bgc, history, Growth; tracer=(:P_1, :unknown), auxiliary
    )
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, history, NPP)
    @test_throws DimensionMismatch diagnostic_at(bgc, [1.0], NPP; auxiliary)

    # The common numerical evaluator remains concrete and differentiable with active parameters.
    selected = Agate.Diagnostics._select_diagnostics(bgc, NPP, :P_1, true)
    @test only(
        @inferred(
            Agate.Diagnostics._evaluate_diagnostics(selected, bgc, state, (auxiliary.PAR,))
        ),
    ) ≈ expected_growth
    active = active_parameters(bgc; maximum_growth_rate=(:P_1,))
    objective(x) = diagnostic_at(
        parameterized(bgc, [x]; active_parameters=active),
        state,
        NPP;
        tracer=:P_1,
        specific=true,
        auxiliary,
    ).P_1
    delta = mu * 1e-4
    @test ForwardDiff.derivative(objective, mu) ≈
        (objective(mu + delta) - objective(mu - delta)) / (2delta) rtol = 1e-6
    p = [1.5mu]
    forcing = (PAR=t -> 100.0 + t / day,)
    problem = ode_problem(
        bgc, runtime_npz_u0(), (0.0, day); p, active_parameters=active, auxiliary=forcing
    )
    sol = solve(problem, Tsit5(); saveat=day / 2)
    @test successful_retcode(sol)
    current = parameterized(bgc, sol.prob.p; active_parameters=active)
    trajectory = biogeochemical_diagnostics(
        current, sol, NPP; tracer=:P_1, specific=true, auxiliary=forcing
    )
    @test trajectory.keys == (:P_1,)
    @test trajectory.times == sol.t
    for (value, u, t) in zip(trajectory.values, sol.u, sol.t)
        @test only(value) ≈ growth_factor(only(p), u[1], forcing.PAR(t))
    end
    sampled = biogeochemical_diagnostics(
        current, sol, NPP; tracer=:P_1, specific=true, times=[day / 4], auxiliary=forcing
    )
    @test only(only(sampled.values)) ≈
        growth_factor(only(p), sol(day / 4)[1], forcing.PAR(day / 4))
    budget = biogeochemical_diagnostics(
        current, sol, Tendency; tracer=:P_1, auxiliary=forcing
    )
    for (values, u, t) in zip(budget.values, sol.u, sol.t)
        expected = current(Val(:P_1), 0, 0, 0, t, u..., forcing.PAR(t))
        @test isapprox(only(values), expected; atol=1e-18, rtol=1e-12)
    end
end

@testset "Diagnostic reconstruction and construction traits" begin
    family = TestNPZFamily()
    plankton_pfts = (P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],))
    bgc, recipe = Agate.Construction.construct_plus_recipe(family; plankton_pfts)
    replayed = Agate.Construction.construct(family, recipe)
    # Default runtime NPZ fixture uses two phytoplankton and two zooplankton classes.
    state = runtime_npz_test_state()
    auxiliary = (PAR=100.0,)
    @test diagnostic_at(bgc, state, GrazingGain; auxiliary) ==
        diagnostic_at(replayed, state, GrazingGain; auxiliary)
    traits = Agate.Construction.active_traits(
        family, recipe; trait_selection=(specificity=(:Z_1,),)
    )
    tau = traits.values .+ 0.1
    p = Agate.Construction.realize_trait_parameters(traits, tau)
    updated = Agate.Construction.construct(
        family; plankton_pfts, parameter_overrides=(specificity=(Z_1=only(tau),),)
    )
    current = parameterized(traits.bgc, p; active_parameters=traits.active_parameters)
    @test diagnostic_at(current, state, GrazingGain; auxiliary).Z_1 ≈
        diagnostic_at(updated, state, GrazingGain; auxiliary).Z_1
end

@testset "BoxModel diagnostic output" begin
    grid = BoxModelGrid()
    bgc = runtime_npz_model(; grid)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(100.0))
    model = BoxModel(; grid, biogeochemistry=Biogeochemistry(bgc; light_attenuation))
    set!(model; runtime_npz_test_state()...)
    par = CenterField(grid)
    set!(par, 100.0)
    tracers = required_biogeochemical_tracers(bgc)
    fields = (; (name => getproperty(model.fields, name) for name in tracers)..., PAR=par)
    mktempdir() do dir
        filename = joinpath(dir, "diagnostics.jld2")
        simulation = Simulation(model; Δt=10minutes, stop_time=20minutes, verbose=false)
        simulation.output_writers[:fields] = JLD2Writer(
            model, fields; filename, schedule=TimeInterval(10minutes), overwrite_files=true
        )
        run!(simulation)
        results = map(name -> FieldTimeSeries(filename, string(name)), keys(fields))
        results = NamedTuple{keys(fields)}(results)
        times = results.N.times
        states = [
            NamedTuple{tracers}(map(name -> results[name][1, 1, 1, i], tracers)) for
            i in eachindex(times)
        ]
        history = (t=times, u=states)
        for selector in (NPP, GrazingLoss, GrazingGain, Tendency)
            @test biogeochemical_diagnostics(bgc, results, selector) ==
                biogeochemical_diagnostics(bgc, history, selector; auxiliary=(PAR=100.0,))
        end
        @test_throws ArgumentError biogeochemical_diagnostics(
            bgc, results, NPP; times=[-1.0]
        )
    end
end

# The same scientific mapping can combine independent fixation and respiratory
# loss processes, rather than identifying photosynthesis with net biomass growth.
struct DiagnosticProductionFamily <: Agate.ModelFamilies.AbstractModelFamily end
function Agate.ModelFamilies.default_components(::DiagnosticProductionFamily)
    return runtime_npz_definition().components
end
function Agate.ModelFamilies.default_processes(::DiagnosticProductionFamily)
    respiration = Mortality(
        LinearMortality();
        plankton=:P,
        products=Products(:N),
        bindings=(rate=:respiration_rate,),
    )
    return merge(runtime_npz_definition().processes, (; respiration))
end
function Agate.Parameters.parameter_definitions(::DiagnosticProductionFamily)
    return merge(runtime_npz_definition().parameters, (respiration_rate=Parameter(1e-6),))
end
function Agate.ModelFamilies.production_processes(::DiagnosticProductionFamily)
    return (
        NPP=(growth_P=1, respiration=-1),
        Photosynthesis=(growth_P=1,),
        Respiration=(respiration=1,),
    )
end

@testset "Explicit production and respiration" begin
    bgc = construct(
        DiagnosticProductionFamily();
        plankton_pfts=(P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],)),
    )
    state = runtime_npz_test_state()
    history = (t=[0.0], u=[state])
    auxiliary = (PAR=100.0,)
    fixation = biogeochemical_diagnostics(
        bgc, history, Photosynthesis; tracer=:P_1, auxiliary
    )
    respiration = biogeochemical_diagnostics(
        bgc, history, Respiration; tracer=:P_1, auxiliary
    )
    npp = biogeochemical_diagnostics(bgc, history, NPP; tracer=:P_1, auxiliary)
    @test only(only(respiration.values)) ≈ state.P_1 * 1e-6
    @test only(only(npp.values)) ≈ only(only(fixation.values)) - state.P_1 * 1e-6
end

@testset "Self-grazing gain and loss" begin
    components = (
        P=Plankton(;
            states=(carbon=:carbon,), reference_state=:carbon, size_structure=[1.0]
        ),
        D=Pool(:carbon),
    )
    grazing = Consumption(
        LinearGrazing();
        consumers=:P,
        resources=:P,
        unassimilated_products=:D,
        bindings=(rate=:rate, palatability=:palatability, assimilation=:assimilation),
    )
    bgc = construct(
        ModelDefinition(;
            components,
            processes=(; grazing),
            parameters=(
                rate=Parameter(0.25),
                palatability=Parameter(0.8),
                assimilation=Parameter(0.6),
            ),
        ),
    )
    history = (t=[0.0], u=[(P_1=2.0, D=0.0)])
    for (selector, expected) in
        ((GrazingLoss, 0.8), (GrazingGain, 0.48), (Grazing, -0.32), (Tendency, -0.32))
        @test diagnostic_at(bgc, only(history.u), selector; tracer=:P_1).P_1 ≈ expected
    end
    for (selector, expected) in ((GrazingLoss, 0.4), (GrazingGain, 0.24))
        @test diagnostic_at(bgc, only(history.u), selector; tracer=:P_1, specific=true).P_1 ≈
            expected
    end
    @test_throws ArgumentError biogeochemical_diagnostics(
        bgc, history, Grazing; tracer=:P_1, specific=true
    )
end
