using Agate: Onyx
using Agate.Introspection: interaction_matrix, plankton_diameters
using Agate.Library.Allometry: AllometricParam, PowerLaw, SplitPowerLaw
using Agate.Construction: export_recipe, import_recipe
using Agate.Runtime: active_parameters, parameterized, realize_parameters
using ForwardDiff
using OceanBioME: BoxModelGrid
using Oceananigans.Biogeochemistry:
    required_biogeochemical_tracers,
    required_biogeochemical_auxiliary_fields,
    biogeochemical_drift_velocity
using Oceananigans.Fields: ZeroField
using Oceananigans.Units: day

@testset "Bundled Onyx model" begin
    family = Onyx.OnyxFamily()
    @test family isa Agate.ModelFamilies.AbstractModelFamily
    @test Agate.Construction.family_id(family) == :Onyx

    bgc = Onyx.construct(; grid=dummy_grid(Float32))
    @test required_biogeochemical_tracers(bgc) == (:N, :D, :P_1, :P_2, :Z_1, :Z_2)
    @test required_biogeochemical_auxiliary_fields(bgc) == (:PAR,)
    @test plankton_diameters(bgc) == Float32[2, 10, 20, 100]
    args = (0, 0, 0, 0, 7.0f0, 1.0f0, 0.01f0, 0.01f0, 0.05f0, 0.05f0, 100.0f0)
    @test isfinite(bgc(Val(:P_1), args...))
    @test iszero(bgc(Val(:T), args...))

    reordered = Onyx.construct(;
        grid=dummy_grid(Float32),
        size_structure=(phytoplankton=(P=[10.0, 2.0],), zooplankton=(Z=[100.0, 20.0],)),
    )
    @test reordered.parameters == bgc.parameters

    phyto_only = Onyx.construct(; size_structure=(zooplankton=0,))
    @test required_biogeochemical_tracers(phyto_only) == (:N, :D, :P_1, :P_2)

    named = Onyx.construct(;
        grid=dummy_grid(Float32),
        size_structure=(
            phytoplankton=(diat=[2.0, 5.0], dino=[8.0]),
            zooplankton=(microzoo=[30.0, 60.0],),
        ),
    )
    @test required_biogeochemical_tracers(named) ==
        (:N, :D, :diat_1, :diat_2, :dino_1, :microzoo_1, :microzoo_2)
    @test size(named.parameters.palatability_matrix) == (2, 3)
    @test named.parameters.assimilation_matrix == fill(0.32f0, 2, 3)

    specific = Onyx.construct(; parameters=(specificity=(Z_1=2.0,),))
    @test specific.parameters.palatability_matrix !=
        Onyx.construct().parameters.palatability_matrix
    interaction = interaction_matrix(bgc, :palatability_matrix)
    shape = size(interaction.matrix)
    explicit = fill(Float32(0.5), shape)
    overridden = Onyx.construct(;
        grid=dummy_grid(Float32), parameters=(palatability_matrix=explicit,)
    )
    @test overridden.parameters.palatability_matrix == explicit
    @test_throws ArgumentError Onyx.construct(;
        grid=dummy_grid(Float32), parameters=(palatability_matrix=zeros(4, 4),)
    )

    allometry = AllometricParam(PowerLaw(); prefactor=2 / day, exponent=-0.15)
    resolved = Onyx.construct(; parameters=(maximum_growth_rate=allometry,))
    @test resolved.parameters.maximum_growth_rate ≈
        Onyx.construct().parameters.maximum_growth_rate

    sinking = Onyx.construct(; sinking_tracers=(P_1=0.1 / day, D=2 / day))
    @test biogeochemical_drift_velocity(sinking, Val(:P_1)).w.data[1, 1, 1] == -0.1 / day
    @test biogeochemical_drift_velocity(sinking, Val(:Z_1)).w == ZeroField()
    @test_throws ArgumentError Onyx.construct(; sinking_tracers=(D=-1.0,))

    law = AllometricParam(
        SplitPowerLaw();
        prefactor=0.5,
        breakpoint=5.0,
        small_exponent=-0.25,
        large_exponent=-0.1,
    )
    overrides = (;
        detritus_remineralization=1e-5,
        maximum_growth_rate=law,
        palatability_matrix=fill(0.3, 2, 2),
    )
    grid = BoxModelGrid(Float32)
    size_structure = (; phytoplankton=(; P=[2.0, 8.0]))
    constructed, recipe = Onyx.construct_plus_recipe(;
        grid, size_structure, parameters=overrides
    )
    @test recipe.family == :Onyx
    @test recipe.variant == :default
    mktemp() do path, io
        close(io)
        export_recipe(path, recipe)
        imported = import_recipe(path)
        @test imported == recipe
        replayed = Onyx.construct(imported; grid)
        @test required_biogeochemical_tracers(replayed) ==
            required_biogeochemical_tracers(constructed)
        @test replayed.parameters == constructed.parameters

        derived = active_parameters(
            replayed;
            maximum_growth_rate=(; prefactor=true),
            palatability_matrix=((:Z_1, :P_2),),
        )
        @test derived.values == Float32[0.5, 0.3]
        # Doubling the prefactor doubles both rates, on either side of the breakpoint.
        expected = [2 .* replayed.parameters.maximum_growth_rate; 0.4f0]
        @test realize_parameters(derived, Float32[1.0, 0.4]) ≈ expected
    end
end

@testset "Reusing a predator-prey map across Onyx models" begin
    select_ratio(bgc) = active_parameters(bgc; optimum_predator_prey_ratio=(:Z_1,))
    active = select_ratio(Onyx.construct())
    p = realize_parameters(active, [8.0])
    equivalent = Onyx.construct()
    runtime = parameterized(equivalent, p; active_parameters=active)
    @test runtime.parameters.palatability_matrix !=
        equivalent.parameters.palatability_matrix
    protected = Onyx.construct(; parameters=(protection=(P_1=0.5,),))
    @test_throws ArgumentError parameterized(protected, p; active_parameters=active)

    size_structure = (phytoplankton=(P=[4.0, 12.0],),)
    target = Onyx.construct(; size_structure)
    state, auxiliary = npzd_state(), (PAR=100.0,)
    @test_throws ArgumentError parameterized(target, p; active_parameters=active)
    @test_throws ArgumentError Agate.Runtime.ode_problem(
        target, state, day; p, active_parameters=active, auxiliary
    )
    updated = select_ratio(target)
    realized = realize_parameters(updated, [8.0])
    fresh = Onyx.construct(;
        size_structure, parameters=(optimum_predator_prey_ratio=(Z_1=8.0,),)
    )
    expected = model_tendencies(fresh, state; auxiliary)
    runtime = parameterized(target, realized; active_parameters=updated)
    test_tendencies(runtime, state, expected; auxiliary)
    problem = Agate.Runtime.ode_problem(
        target, state, day; p=realized, active_parameters=updated, auxiliary
    )
    @test initial_rhs(problem) ≈ collect(values(expected))
end

@testset "Shared predator-prey ratio" begin
    # With zero exponent the prefactor sets the ratio for every predator size.
    law = AllometricParam(PowerLaw(); prefactor=10.0, exponent=0.0)
    bgc = Onyx.construct(; parameters=(optimum_predator_prey_ratio=law,))
    shared = active_parameters(bgc; optimum_predator_prey_ratio=(prefactor=true,))
    independent = active_parameters(bgc; optimum_predator_prey_ratio=true)
    @test shared.labels == ("optimum_predator_prey_ratio.prefactor",)
    @test independent.values == [10.0, 10.0]
    @test realize_parameters(shared, [8.0]) == realize_parameters(independent, [8.0, 8.0])

    total(ratios) = sum(independent.parameter_map(ratios))
    partials = ForwardDiff.gradient(total, [8.0, 8.0])
    derivative = ForwardDiff.derivative(x -> sum(shared.parameter_map([x])), 8.0)
    @test all(!iszero, partials)
    @test derivative ≈ sum(partials)
    h = 1e-5
    @test derivative ≈ (total(fill(8 + h, 2)) - total(fill(8 - h, 2))) / (2h)
end

@testset "Inspecting active Onyx parameters ($T)" for T in (Float32, Float64)
    fixed = T(1e-5)
    base = Onyx.construct(; scalar_type=T, parameters=(maximum_growth_rate=(P_2=fixed,),))
    active = active_parameters(
        base; palatability_matrix=((:Z_2, :P_1),), maximum_growth_rate=(exponent=true,)
    )
    p = realize_parameters(active, T[0.37, 0])
    runtime = parameterized(base, p; active_parameters=active)

    # A zero exponent gives the prefactor for P_1. P_2 has an explicit override.
    growth = T[2 / day, fixed]
    weights = copy(base.parameters.palatability_matrix)
    weights[2, 1] = T(0.37)
    parameters = (; maximum_growth_rate=growth, palatability_matrix=weights)
    rebuilt = Onyx.construct(; scalar_type=T, parameters)

    pal = interaction_matrix(runtime, :palatability_matrix)
    @test (pal.rows[2], pal.columns[1]) == (:Z_2, :P_1)
    A = pal.matrix
    @test A[2] == weights[2, 1]
    @test A[CartesianIndex(2, 1)] == A[2, 1] == weights[2, 1]
    @test all(A[i] == weights[i] for i in eachindex(A))
    @test collect(A) == weights
    rates = runtime.parameters.maximum_growth_rate
    @test collect(rates) == [rates[1], rates[2]] == growth
    @test Tuple(rates) == Tuple(growth)
    @test runtime.parameters.nutrient_half_saturation ==
        base.parameters.nutrient_half_saturation

    state, auxiliary = npzd_state(T), (PAR=T(100),)
    expected = model_tendencies(rebuilt, state; auxiliary)
    test_tendencies(runtime, state, expected; auxiliary)

    views = (maximum_growth_rate=view(growth, :), palatability_matrix=view(weights, :, :))
    from_views = Onyx.construct(; scalar_type=T, parameters=views)
    test_tendencies(from_views, state, expected; auxiliary)

    snapshot = copy(A)
    p .*= T(0.5)
    @test A[2] == weights[2] / 2
    @test snapshot == weights
end

@testset "Bundled Onyx ForwardDiff" begin
    mu0 = 0.7 / day
    function tendency(mu)
        T = typeof(mu)
        bgc = Onyx.construct(;
            scalar_type=T, parameters=(maximum_growth_rate=[mu, T(0.7 / day)],)
        )
        return bgc(
            Val(:P_1), 0, 0, 0, 0, T(7), T(1), T(0.01), T(0.01), T(0.05), T(0.05), T(100)
        )
    end
    derivative = ForwardDiff.derivative(tendency, mu0)
    delta = mu0 * 1e-6
    finite_difference = (tendency(mu0 + delta) - tendency(mu0 - delta)) / (2delta)
    @test isfinite(derivative)
    @test isapprox(derivative, finite_difference; rtol=1e-4, atol=1e-10)
end

@testset "Bundled Onyx scientific rates" begin
    bgc = Onyx.construct()
    tracers = (N=7.0, D=0.2, P_1=0.01, P_2=0.1, Z_1=0.01, Z_2=0.02)
    auxiliary = (PAR=100.0,)
    # Independent v0.20.0 Onyx rates in mmol N m⁻³ d⁻¹, rounded to 12 decimal places.
    daily = (
        N=-0.058361278052,
        D=-0.015050330628,
        P_1=0.014654847365,
        P_2=0.060198893374,
        Z_1=-0.000500850063,
        Z_2=-0.000941281997,
    )
    expected = map(rate -> rate / day, daily)
    t = test_tendencies(bgc, tracers, expected; auxiliary, atol=1e-12 / day)
    @test isapprox(sum(values(t)), 0; atol=10 * eps(sum(abs, values(t))))

    net = diagnostic_at(bgc, tracers, Agate.Diagnostics.Mortality; auxiliary)
    losses = diagnostic_at(bgc, tracers, Agate.Diagnostics.MortalityLoss; auxiliary)
    fraction = 0.2
    @test net.Mortality_N ≈ fraction * sum(values(losses))
    @test net.Mortality_D ≈ (1 - fraction) * sum(values(losses))

    # With plankton absent, detritus remineralization is the only active process.
    detritus_only = (N=7.0, D=0.2, P_1=0.0, P_2=0.0, Z_1=0.0, Z_2=0.0)
    remineralization = 0.1213 / day * detritus_only.D
    test_tendencies(
        bgc, detritus_only, (N=remineralization, D=-remineralization); auxiliary
    )
end
