using Agate.Diagnostics
using Agate.Components: Plankton, Pool
using Agate.Construction: construct
using Agate.Parameters: Parameter
using Agate.Processes: Linear, Products, ModelDefinition
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Units: day
using Agate.Runtime: active_parameters, ode_problem, parameterized
using ForwardDiff
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode, remake
using DiffEqCallbacks: SavedValues, SavingCallback
import Oceananigans
import Enzyme

include("gradient_helpers.jl")

struct LinearPAR{Slope}
    slope::Slope
end

(light::LinearPAR)(t) = 5.0 + light.slope * t

@testset "Process diagnostics" begin
    bgc = npzd_model()
    state = npzd_state()
    auxiliary = (PAR=100.0,)
    params = bgc.parameters
    absent = merge(state, (P_1=0.0,))
    for (kind, name) in (
        (Growth, :growth_P),
        (Grazing, :grazing_Z_on_P),
        (Remineralization, :remineralization),
    )
        @test values(diagnostic_at(bgc, state, kind; auxiliary)) ==
            values(diagnostic_at(bgc, state, name; auxiliary))
    end
    @test diagnostic_at(bgc, state, (Growth, Remineralization); auxiliary) == merge(
        diagnostic_at(bgc, state, Growth; auxiliary),
        diagnostic_at(bgc, state, Remineralization; auxiliary),
    )
    @test diagnostic_at(bgc, state, Tendency; tracer=(:P, :P_1), auxiliary) ==
        diagnostic_at(bgc, state, Tendency; tracer=:P, auxiliary)

    # Raw process diagnostics return signed contributions to each affected tracer.
    tendency = diagnostic_at(bgc, state, Tendency; auxiliary)
    expected = model_tendencies(bgc, state; auxiliary)
    @test keys(tendency) == map(name -> Symbol("Tendency_", name), keys(expected))
    @test all(
        isapprox(tendency[Symbol("Tendency_", name)], value; atol=1e-18, rtol=1e-12) for
        (name, value) in pairs(expected)
    )
    growth = diagnostic_at(bgc, state, Growth; auxiliary)
    @test growth.Growth_N < 0 && growth.Growth_P_1 > 0
    @test diagnostic_at(bgc, state, Growth; tracer=:P_1, auxiliary) ==
        (Growth_P_1=growth.Growth_P_1,)
    @test diagnostic_at(bgc, state, Remineralization; auxiliary).Remineralization_D ≈
        -state.D * params.detritus_remineralization

    mu, alpha, half = params.maximum_growth_rate[1],
    params.alpha[1],
    params.nutrient_half_saturation[1]
    function growth_factor(mu, N, PAR)
        light = alpha * PAR
        return mu * light / sqrt(mu^2 + light^2) * N / (half + N)
    end
    expected_growth = growth_factor(mu, state.N, auxiliary.PAR)
    npp = biogeochemical_diagnostics(bgc, NPP; tracer=:P_1)
    specific_npp = biogeochemical_diagnostics(bgc, NPP; tracer=:P_1, specific=true)
    normalized = biogeochemical_diagnostics(bgc, NPP; tracer=:P_1, normalize_by=:P_1)
    @test keys(npp) == (:NPP_P_1,)
    @test keys(specific_npp) == (:NPP_P_1_specific,)
    @test keys(normalized) == (:NPP_P_1_per_P_1,)
    for s in (state, absent)
        @test only(npp(bgc, s; auxiliary)) ≈ expected_growth * s.P_1
        @test only(specific_npp(bgc, s; auxiliary)) ≈ expected_growth
        @test only(normalized(bgc, s; auxiliary)) ≈ expected_growth
    end
    @testset "Time-dependent light forcing" begin
        light = LinearPAR(10.0 / day)
        production(t) = growth_factor(mu, state.N, light(t)) * state.P_1
        for t in (0.0, day)
            reference = model_tendencies(bgc, state; auxiliary=(PAR=light(t),))
            for PAR in (light(t), x -> light(x), light)
                drivers = (; PAR)
                prob = ode_problem(bgc, state, day; auxiliary=drivers)
                du = similar(prob.u0)
                prob.f(du, prob.u0, prob.p, t)
                @test all(isapprox.(du, values(reference)))
                @test only(npp(bgc, state; auxiliary=drivers, t)) ≈ production(t)
            end
        end
        rate(t) = only(npp(bgc, state; auxiliary=(PAR=light,), t))
        @test ForwardDiff.derivative(rate, day / 2) ≈
            ForwardDiff.derivative(production, day / 2)
    end
    for (selector, denominator) in ((NPP, :N), (NPP, :P), (Light, :P_1))
        @test_throws ArgumentError biogeochemical_diagnostics(
            bgc, selector; tracer=:P_1, normalize_by=denominator
        )
    end
    consumer_absent = merge(state, (Z_1=0.0,))
    function specific_ingestion(s, j, k)
        food = sum(params.palatability_matrix[j, l] * s[Symbol("P_$l")] for l in 1:2)
        return params.maximum_predation_rate[j] * params.palatability_matrix[j, k] /
               (params.holling_half_saturation[j] + food)
    end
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
        absolute = biogeochemical_diagnostics(bgc, selector; tracer)
        specific_rate = biogeochemical_diagnostics(bgc, selector; tracer, specific=true)
        states = (state, absent, consumer_absent)
        @test all(s -> only(specific_rate(bgc, s; auxiliary)) ≈ expected(s), states)
        @test all(s -> only(absolute(bgc, s; auxiliary)) ≈ expected(s) * s[tracer], states)
    end
    for (selector, expected) in (
        (Light, alpha * auxiliary.PAR / sqrt(mu^2 + (alpha * auxiliary.PAR)^2)),
        (NutrientResponse, state.N / (half + state.N)),
    )
        factor = biogeochemical_diagnostics(bgc, selector; tracer=:P_1)
        @test all(s -> only(factor(bgc, s; auxiliary)) ≈ expected, (state, absent))
    end
    expected = diagnostic_at(bgc, state, NPP; tracer=:P, auxiliary)
    for tracer in ((:P_1, :P_2), [:P_1, :P_2], Agate.Introspection.plankton_tracers(bgc))
        @test diagnostic_at(bgc, state, NPP; tracer, auxiliary) == expected
    end
    @test_throws ArgumentError biogeochemical_diagnostics(
        bgc, NPP; specific=true, normalize_by=:P_1
    )
    ambiguous = npzd_model(; plankton_pfts=(P=(P=[2.0], Q=[10.0]), Z=(Z=[20.0, 100.0],)))
    @test_throws "Ambiguous tracer group :P" biogeochemical_diagnostics(
        ambiguous, NPP; tracer=:P
    )
    @test length(biogeochemical_diagnostics(ambiguous, NPP; tracer=[:P_1, :Q_1])) == 2
    @test_throws "inputs do not match" Agate.Runtime.prepare_ode_diagnostics(ambiguous, npp)
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, Photosynthesis)
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, Grazing; specific=true)
    @test_throws ArgumentError biogeochemical_diagnostics(bgc, :not_a_process)
    @test_throws ArgumentError biogeochemical_diagnostics(
        bgc, Growth; tracer=(:P_1, :unknown)
    )
    @test_throws ArgumentError npp(bgc, state)
    @test_throws DimensionMismatch npp(bgc, [1.0]; auxiliary)
    @test_throws DimensionMismatch npp(bgc, state, ())
    @test_throws DimensionMismatch npp(bgc, state, (100.0, 20.0))

    # Test the public numerical evaluator's inference and active parameters.
    @test only(@inferred(specific_npp(bgc, state, (auxiliary.PAR,)))) ≈ expected_growth
    active = active_parameters(bgc; maximum_growth_rate=(:P_1,))
    objective(x) = only(
        specific_npp(parameterized(bgc, [x]; active_parameters=active), state; auxiliary),
    )
    delta = mu * 1e-4
    @test ForwardDiff.derivative(objective, mu) ≈
        (objective(mu + delta) - objective(mu - delta)) / (2delta) rtol = 1e-6
    p = [1.5mu]
    forcing = (PAR=t -> 100.0 + t / day,)
    problem = ode_problem(
        bgc, npzd_u0(), (0.0, day); p, active_parameters=active, auxiliary=forcing
    )
    # Sample during the solve, including the active parameters supplied by remake.
    rates = specific_npp
    problem = remake(problem; p=[1.6mu])
    current = parameterized(bgc, problem.p; active_parameters=active)
    saved = SavedValues(Float64, typeof(rates(current, problem.u0; auxiliary=forcing)))
    sample(u, t, integrator) = rates(
        parameterized(bgc, integrator.p; active_parameters=active),
        u;
        auxiliary=forcing,
        t,
    )
    times = [0.0, day / 2, day]
    callback = SavingCallback(sample, saved; saveat=times)
    sol = solve(problem, Tsit5(); saveat=times, callback)
    @test successful_retcode(sol)
    @test saved.t == sol.t == times
    @test only.(saved.saveval) ≈ [
        growth_factor(only(problem.p), N, forcing.PAR(t)) for
        (N, t) in zip(sol[:N, :], sol.t)
    ]
end

@testset "Diagnostic reconstruction and construction traits" begin
    family = TestNPZFamily()
    plankton_pfts = (P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],))
    bgc, recipe = Agate.Construction.construct_plus_recipe(family; plankton_pfts)
    replayed = Agate.Construction.construct(family, recipe)
    # Default NPZD fixture uses two phytoplankton and two zooplankton classes.
    state = npzd_state()
    auxiliary = (PAR=100.0,)
    @test diagnostic_at(bgc, state, GrazingGain; auxiliary) ==
        diagnostic_at(replayed, state, GrazingGain; auxiliary)
    prepared = biogeochemical_diagnostics(bgc, GrazingGain)
    @test_throws "this model construction" Agate.Runtime.prepare_ode_diagnostics(
        replayed, prepared
    )
    @test_throws "this model construction" prepared(replayed, state; auxiliary)
    # Four inputs map to four matrix entries. Length alone cannot distinguish the two.
    derived = active_parameters(
        replayed; specificity=(:Z_2, :Z_1), optimum_predator_prey_ratio=(:Z_1, :Z_2)
    )
    inputs = [0.6, 0.4, 8.0, 13.0]
    p = Agate.Runtime.realize_parameters(derived, inputs)
    @test length(p) == length(inputs) && p != inputs
    updated = construct(
        family;
        plankton_pfts,
        parameter_overrides=(
            specificity=(Z_1=0.4, Z_2=0.6), optimum_predator_prey_ratio=(Z_1=8.0, Z_2=13.0)
        ),
    )
    current = parameterized(replayed, p; active_parameters=derived)
    state = (; state..., P_2=0.03, Z_2=0.02)
    reference = model_tendencies(updated, state; auxiliary)
    test_tendencies(current, state, reference; auxiliary)
    problem = ode_problem(replayed, state, day; p, active_parameters=derived, auxiliary)
    @test all(isapprox.(initial_rhs(problem), values(reference)))
    selectors = (GrazingGain, GrazingLoss)
    expected = diagnostic_at(updated, state, selectors; auxiliary)
    actual = diagnostic_at(current, state, selectors; auxiliary)
    @test keys(actual) == keys(expected)
    @test all(actual[name] ≈ value for (name, value) in pairs(expected))
end

# A provider defines scientific quantities through the public extension hook.
struct DiagnosticProductionFamily <: Agate.ModelFamilies.AbstractModelFamily end
Agate.Construction.family_id(::DiagnosticProductionFamily) = :DiagnosticProduction
function Agate.ModelFamilies.component_definitions(::DiagnosticProductionFamily)
    return npzd_definition().components
end
function Agate.ModelFamilies.process_definitions(::DiagnosticProductionFamily)
    respiration = Mortality(
        Linear(); plankton=:P, products=Products(:N), bindings=(rate=:respiration_rate,)
    )
    return merge(npzd_definition().processes, (; respiration))
end
function Agate.Parameters.parameter_definitions(::DiagnosticProductionFamily)
    return merge(
        npzd_definition().parameter_definitions, (respiration_rate=Parameter(1e-6),)
    )
end
function Agate.Diagnostics.diagnostic_terms(
    ::DiagnosticProductionFamily, bgc, ::Type{Photosynthesis}; kwargs...
)
    return process_terms(bgc, :growth_P; participant=:plankton, quantity=:gross, kwargs...)
end
function Agate.Diagnostics.diagnostic_terms(
    ::DiagnosticProductionFamily, bgc, ::Type{Respiration}; kwargs...
)
    return process_terms(
        bgc,
        :respiration;
        participant=:inventory,
        quantity=:gross,
        reference=:plankton,
        kwargs...,
    )
end
function Agate.Diagnostics.diagnostic_terms(
    provider::DiagnosticProductionFamily, bgc, ::Type{NPP}; kwargs...
)
    production = diagnostic_terms(provider, bgc, Photosynthesis; kwargs...)
    respiration = diagnostic_terms(provider, bgc, Respiration; kwargs...)
    return map(production, respiration) do gains, losses
        return (gains..., map(loss -> (model, inputs) -> -loss(model, inputs), losses)...)
    end
end

struct IncompleteProduction{Quantity} end
function Agate.Diagnostics.diagnostic_terms(
    ::IncompleteProduction{Q}, bgc, ::Type{Q}; kwargs...
) where {Q}
    return diagnostic_terms(DiagnosticProductionFamily(), bgc, Q; kwargs...)
end

@testset "Explicit production and respiration" begin
    family = DiagnosticProductionFamily()
    plankton_pfts = (P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],))
    bgc, recipe = Agate.Construction.construct_plus_recipe(family; plankton_pfts)
    state = npzd_state()
    auxiliary = (PAR=100.0,)
    definition = ModelDefinition(family)
    selectors = (Photosynthesis, Respiration, NPP)
    direct = construct(definition; plankton_pfts, diagnostic_provider=family)
    derived = active_parameters(direct; specificity=(:Z_1,))
    p = Agate.Runtime.realize_parameters(derived, derived.values)
    expected = only(diagnostic_at(npzd_model(), state, NPP; tracer=:P_1, auxiliary))
    expected_rates = (expected / state.P_1, 1e-6, expected / state.P_1 - 1e-6)
    current = parameterized(direct, p; active_parameters=derived)
    for model in (bgc, direct, current, construct(family, recipe))
        rates = diagnostic_at(model, state, selectors; tracer=:P_1, auxiliary)
        @test all(isapprox.(values(rates), state.P_1 .* expected_rates))
    end
    for options in ((;), (specific=true,), (normalize_by=:P_1,))
        prepared = biogeochemical_diagnostics(bgc, selectors; tracer=:P_1, options...)
        for biomass in (state.P_1, 0.0)
            current = merge(state, (P_1=biomass,))
            factor = isempty(options) ? biomass : 1.0
            actual = values(@inferred(prepared(bgc, current, (auxiliary.PAR,))))
            @test all(isapprox.(actual, factor .* expected_rates))
        end
    end
    rates = biogeochemical_diagnostics(bgc, NPP; tracer=:P_1)
    active = active_parameters(bgc; respiration_rate=(:P_1,))
    objective(x) =
        only(rates(parameterized(bgc, [x]; active_parameters=active), state; auxiliary))
    @test objective(2e-6) ≈ expected - state.P_1 * 2e-6
    @test ForwardDiff.derivative(objective, 1e-6) ≈ -state.P_1
    gradient = reverse_gradient(p -> objective(only(p)), [1e-6])
    @test only(gradient) ≈ -state.P_1

    for quantity in (Photosynthesis, Respiration)
        incomplete = construct(
            definition; plankton_pfts, diagnostic_provider=IncompleteProduction{quantity}()
        )
        @test_throws "Define NPP explicitly" biogeochemical_diagnostics(incomplete, NPP)
    end
    for (process, options) in (
        (:missing, (;)),
        (:growth_P, (quantity=:unknown,)),
        (:growth_P, (quantity=:gross,)),
        (:growth_P, (participant=:missing,)),
        (:growth_P, (reference=:missing,)),
        (:respiration, (reference=:missing,)),
    )
        @test_throws ArgumentError process_terms(bgc, process; options...)
    end

    prepared = biogeochemical_diagnostics(bgc, selectors; tracer=:P_1)
    solution = solve(
        ode_problem(bgc, npzd_u0(), (0.0, day); auxiliary, diagnostics=prepared),
        Tsit5();
        abstol=1e-12,
        reltol=1e-10,
    )
    @test successful_retcode(solution)
    @test solution[:NPP_P_1, end] ≈
        solution[:Photosynthesis_P_1, end] - solution[:Respiration_P_1, end]

    light_attenuation = OceanBioME.PrescribedPhotosyntheticallyActiveRadiation(
        Oceananigans.Fields.ConstantField(auxiliary.PAR)
    )
    box = OceanBioME.BoxModel(;
        biogeochemistry=OceanBioME.Biogeochemistry(bgc; light_attenuation)
    )
    Oceananigans.set!(box; state...)
    fields = biogeochemical_fields(box, selectors; tracer=:P_1)
    foreach(Oceananigans.compute!, values(fields))
    @test all(
        fields[name][1, 1, 1] ≈ value for
        (name, value) in pairs(prepared(bgc, state; auxiliary))
    )
end

@testset "Self-grazing gain and loss" begin
    components = (
        P=Plankton(;
            states=(carbon=:carbon,), reference_state=:carbon, size_structure=[1.0]
        ),
        D=Pool(:carbon),
    )
    grazing = Consumption(
        Linear();
        consumers=:P,
        resources=:P,
        unassimilated_products=:D,
        bindings=(rate=:rate, palatability=:palatability, assimilation=:assimilation),
    )
    bgc = construct(
        ModelDefinition(;
            components,
            processes=(; grazing),
            parameter_definitions=(
                rate=Parameter(0.25),
                palatability=Parameter(0.8),
                assimilation=Parameter(0.6),
            ),
        ),
    )
    state = (P_1=2.0, D=0.0)
    routes = only(Agate.Introspection.realized_rate_records(bgc, Grazing)).routes
    @test sort([route.sign for route in routes if route.target === :P_1]) == [-1, 1]
    terms = process_terms(bgc, Grazing)
    @test keys(terms) == (:P_1, :D)
    inputs = model_inputs(bgc, state)
    @test all(isapprox.(map(term -> term(bgc, inputs), terms.P_1), (-0.8, 0.48)))
    for (selector, expected) in
        ((GrazingLoss, 0.8), (GrazingGain, 0.48), (Grazing, -0.32), (Tendency, -0.32))
        @test only(diagnostic_at(bgc, state, selector; tracer=:P_1)) ≈ expected
    end
    for (selector, expected) in ((GrazingLoss, 0.4), (GrazingGain, 0.24))
        @test only(diagnostic_at(bgc, state, selector; tracer=:P_1, specific=true)) ≈
            expected
    end
    @test_throws ArgumentError biogeochemical_diagnostics(
        bgc, Grazing; tracer=:P_1, specific=true
    )
end

@testset "Fixed nitrate box ODE" begin
    bgc = npzd_growth_fixture()
    initial_conditions = npzd_state()
    auxiliary = (PAR=100.0,)
    idx = Agate.Introspection.tracer_indices(bgc)
    fixed_tracers = [:N]
    fixed = ode_problem(bgc, initial_conditions, day; auxiliary, fixed_tracers)
    empty!(fixed_tracers)
    free = ode_problem(bgc, initial_conditions, day; auxiliary, fixed_tracers)

    du, du_fixed = initial_rhs(free), initial_rhs(fixed)
    @test !iszero(du[idx.N])
    @test iszero(du_fixed[idx.N])
    @test du_fixed[idx.P_1] ≈ du[idx.P_1]

    sol = solve(fixed, Tsit5(); saveat=day / 4)
    @test successful_retcode(sol)
    @test all(u -> u[idx.N] == initial_conditions.N, sol.u)
    @test sol.u[end][idx.P_1] != initial_conditions.P_1

    rates = biogeochemical_diagnostics(bgc, NPP; tracer=:P_1)
    with_diagnostics = ode_problem(
        bgc, initial_conditions, day; auxiliary, fixed_tracers=(:N,), diagnostics=rates
    )
    du_diagnostic = initial_rhs(with_diagnostics)
    @test iszero(du_diagnostic[idx.N])
    @test du_diagnostic[end] ≈ only(rates(bgc, initial_conditions; auxiliary))
    @test_throws ArgumentError ode_problem(
        bgc, initial_conditions, day; auxiliary, fixed_tracers=(:unknown,)
    )
end

@testset "Online integrated diagnostic rates" begin
    # A linear mortality model supplies an exact integral, not a second numerical
    # implementation of the same diagnostic expression.
    components = (
        P=Plankton(;
            states=(carbon=:carbon,), reference_state=:carbon, size_structure=[1.0]
        ),
        D=Pool(:carbon),
        inert=Pool(:carbon),
    )
    mortality = Mortality(
        Linear(); plankton=:P, products=Products(:D), bindings=(rate=:rate,)
    )
    bgc = construct(
        ModelDefinition(;
            components,
            processes=(; mortality),
            parameter_definitions=(rate=Parameter(0.25),),
        ),
    )
    names = required_biogeochemical_tracers(bgc)
    u0 = [name === :P_1 ? 2.0 : 0.0 for name in names]
    rates = biogeochemical_diagnostics(bgc, (MortalityLoss, Mortality); tracer=:P_1)
    @test keys(rates) == (:MortalityLoss_P_1, :Mortality_P_1)
    tspan = (0.0, 4.0)
    tendency = diagnostic_at(bgc, u0, Tendency)
    @test keys(tendency) == map(name -> Symbol("Tendency_", name), names)
    @test tendency.Tendency_inert == 0.0
    @test_throws ArgumentError ode_problem(bgc, u0, tspan; diagnostics=1)
    problem = ode_problem(bgc, u0, tspan; diagnostics=rates)
    invalid = remake(problem; u0)
    @test_throws DimensionMismatch invalid.f(similar(u0), u0, invalid.p, 0.0)
    # The shorthand and prepared selection should agree, including no effect on
    # the original prognostic trajectory beyond numerical solver tolerance.
    base, selected, shorthand = map(((), rates, (MortalityLoss,))) do diagnostics
        prob = ode_problem(bgc, u0, tspan; diagnostics)
        solve(prob, Tsit5(); abstol=1e-12, reltol=1e-10, saveat=1.0)
    end
    @test all(successful_retcode, (base, selected, shorthand))
    @test Array(selected)[1:length(u0), :] ≈ Array(base)
    @test Array(shorthand) ≈ Array(selected)[1:(end - 1), :]
    expected = 2 .* (1 .- exp.(-0.25 .* selected.t))
    @test base[:P_1, :] ≈ 2 .- expected
    @test all(iszero, base[:inert, :])
    @test selected[:MortalityLoss_P_1, :] ≈ expected
    @test selected[:Mortality_P_1, :] ≈ -expected
    @test shorthand[:MortalityLoss_P_1, :] ≈ expected

    collision = construct(np_growth_definition(1.0; nutrient_tracer=:Tendency_P_1))
    @test_throws "must be distinct" ode_problem(
        collision, [1.0, 1.0], day; diagnostics=Tendency
    )
end

module DownstreamDiagnostics
using Agate.Diagnostics: NPP
import Agate.Diagnostics: diagnostic_terms

struct TotalNPP end
function diagnostic_terms(
    bgc, ::Type{TotalNPP}; tracer=nothing, specific=false, normalize_by=nothing
)
    !specific && isnothing(normalize_by) ||
        throw(ArgumentError("TotalNPP sums absolute production rates."))
    outputs = diagnostic_terms(bgc, NPP; tracer)
    return (; total=Tuple(Iterators.flatten(values(outputs))))
end

struct InvalidDiagnostic{Case} end
function diagnostic_terms(bgc, ::Type{InvalidDiagnostic{Case}}; kwargs...) where {Case}
    return ((), (;), (total=(),), (total=1.0,))[Case]
end
function diagnostic_terms(
    ::InvalidDiagnostic{Case}, bgc, ::Type{NPP}; kwargs...
) where {Case}
    return diagnostic_terms(bgc, InvalidDiagnostic{Case}; kwargs...)
end
end

@testset "Downstream diagnostic extension" begin
    bgc, state = npzd_model(), npzd_state()
    auxiliary = (PAR=100.0,)
    selector = DownstreamDiagnostics.TotalNPP
    rates = biogeochemical_diagnostics(bgc, selector)
    npp = diagnostic_at(bgc, state, NPP; auxiliary)
    @test keys(rates) == (:TotalNPP_total,)
    @test only(@inferred(rates(bgc, state, (auxiliary.PAR,)))) ≈ sum(values(npp))
    @test diagnostic_at(bgc, state, (NPP, selector); auxiliary) ==
        merge(npp, (TotalNPP_total=sum(values(npp)),))
    @test only(diagnostic_at(bgc, state, selector; tracer=:P_1, auxiliary)) == npp.NPP_P_1
    for options in ((specific=true,), (normalize_by=:P_1,))
        @test_throws ArgumentError biogeochemical_diagnostics(bgc, selector; options...)
    end
    @test_throws "realized tracer" biogeochemical_diagnostics(
        bgc, selector; normalize_by=:missing
    )
    explicit = construct(
        DiagnosticProductionFamily();
        plankton_pfts=(P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],)),
    )
    @test only(diagnostic_at(explicit, state, selector; auxiliary)) ≈
        sum(values(diagnostic_at(explicit, state, NPP; auxiliary)))
    for case in 1:4
        @test_throws ArgumentError biogeochemical_diagnostics(
            bgc, DownstreamDiagnostics.InvalidDiagnostic{case}
        )
        invalid = construct(
            npzd_definition();
            diagnostic_provider=DownstreamDiagnostics.InvalidDiagnostic{case}(),
        )
        @test_throws ArgumentError biogeochemical_diagnostics(invalid, NPP)
    end
end
