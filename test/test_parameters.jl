using Agate
using Enzyme
using ForwardDiff
using Agate.Components: component_entities
using Agate.Introspection: pfts, runtime_parameter_names
using Agate.Construction: construct
using Agate.Runtime: Shared, active_parameters, realize_parameters
using Test

import Agate.Parameters:
    ByComponent,
    ByPFT,
    NoDefault,
    DerivedDefault,
    ConstructionParameter,
    Parameter,
    InteractionMatrix,
    derive_default,
    prepare_default

include("gradient_helpers.jl")

struct AddOneDefault end

function derive_default(
    ::AddOneDefault, ::Agate.Processes.ModelDefinition, ::Any, params::NamedTuple
)
    return params.base + one(params.base)
end

struct AddTraitsDefault end

function derive_default(
    ::AddTraitsDefault, ::Agate.Processes.ModelDefinition, ::Any, params::NamedTuple
)
    return params.base + params.shift
end

struct ShiftedRateDefault end

function derive_default(
    ::ShiftedRateDefault, ::Agate.Processes.ModelDefinition, ::Any, ::NamedTuple
)
    return view([0.0, 1e-5], Base.IdentityUnitRange(2:2))
end

function derived_default_definition()
    components = (
        D=Agate.Components.Pool(:nitrogen),
        E=Agate.Components.Pool(:nitrogen),
        N=Agate.Components.Pool(:nitrogen),
    )
    processes = (
        remineralization=Agate.Processes.Remineralization(
            Agate.Processes.Linear(); sources=:D, destination=:N, bindings=(rate=(D=:top,),)
        ),
        other_remineralization=Agate.Processes.Remineralization(
            Agate.Processes.Linear();
            sources=:E,
            destination=:N,
            bindings=(rate=(E=:other,),),
        ),
    )
    parameter_definitions = (
        base=ConstructionParameter(2.0),
        shift=ConstructionParameter(1.0),
        top=Parameter(DerivedDefault(AddOneDefault(); deps=(:base,))),
        other=Parameter(DerivedDefault(AddTraitsDefault(); deps=(:base, :shift))),
    )
    return Agate.Processes.ModelDefinition(; components, processes, parameter_definitions)
end

@testset "Parameter definitions and derived defaults" begin
    @testset "Direct model" begin
        definitions = npzd_definition().parameter_definitions
        bgc = npzd_model(; grid=dummy_grid(Float32))

        @test all(name -> hasproperty(definitions, name), runtime_parameter_names(bgc))
    end

    @testset "Overrides of indexed parameters" begin
        @test_throws ArgumentError ByPFT(0.1; P=[0.2])
        test_construction_error(
            np_growth_definition(ByPFT(0.1; Typo=0.2)), "maximum_growth_rate", "Typo"
        )
        test_construction_error(
            np_growth_definition(0.1),
            "ambiguous",
            "A_1";
            plankton_pfts=(P=(A=[1.0], A_1=[2.0]),),
            parameter_overrides=(maximum_growth_rate=(A_1=0.2,),),
        )
        pfts = (P=(P=[1.0, 2.0, 3.0],), Z=(Z=[10.0, 20.0],))
        realized(overrides) =
            npzd_model(; plankton_pfts=pfts, parameters=overrides, scalar_type=Float32).parameters
        params = realized((;
            maximum_growth_rate=3e-5, palatability_matrix=0.4, assimilation_efficiency=0.6
        ))
        @test params.assimilation_matrix == fill(0.6f0, 2, 3)
        @test eltype(params.maximum_growth_rate) ===
            eltype(params.palatability_matrix) ===
            Float32

        for T in (Float32, Float64)
            overrides = (
                maximum_growth_rate=fill(T(3e-5), 3),
                palatability_matrix=fill(T(0.4), 2, 3),
                assimilation_efficiency=fill(T(0.6), 2),
            )
            stored = realized(overrides)
            overrides.maximum_growth_rate[1] = 0
            overrides.palatability_matrix[1, 1] = 0
            @test stored == params
            @test eltype(stored.maximum_growth_rate) ===
                eltype(stored.palatability_matrix) ===
                Float32
        end

        for invalid in (
            (maximum_growth_rate=(Z=1.0,),),
            (maximum_growth_rate=(P=[1.0],),),
            (maximum_growth_rate=(unknown=0.1,),),
            (palatability_matrix=(Z=0.7,),),
            (maximum_growth_rate=-1.0,),
            (maximum_growth_rate=true,),
            (maximum_growth_rate=[1.0],),
            (maximum_growth_rate=fill(3e-5, 3, 1),),
            (maximum_growth_rate=[1.0, 2.0, Inf],),
            (palatability_matrix=[0.1 0.2 0.3; 0.4 0.5 NaN],),
            (assimilation_matrix=1.1,),
            (assimilation_efficiency=fill(0.6, 5),),
            (palatability_matrix=fill(0.4, 3, 2),),
            (palatability_matrix=fill(0.4, 6),),
        )
            @test_throws ArgumentError realized(invalid)
        end
    end

    @testset "One-based parameter storage" begin
        shifted = Base.IdentityUnitRange(2:2)
        rate = view([0.0, 1e-5], shifted)
        for overrides in (
            (maximum_growth_rate=rate,),
            (palatability_matrix=view([0.0 0.3], :, shifted),),
            (assimilation_efficiency=view([0.0, 0.2], shifted),),
        )
            name = only(keys(overrides))
            test_construction_error(
                direct_npz_definition(),
                ":$name",
                "one-based";
                parameter_overrides=overrides,
            )
        end
        test_construction_error(
            np_growth_definition(rate),
            ":maximum_growth_rate",
            "one-based";
            parameter_overrides=(maximum_growth_rate=(P_1=2e-5,),),
        )
        test_construction_error(
            np_growth_definition(DerivedDefault(ShiftedRateDefault())),
            ":maximum_growth_rate",
            "one-based",
        )
    end

    @testset "Derived default dependency resolution" begin
        definition = derived_default_definition()
        function resolved(overrides=(;))
            params = construct(definition; parameter_overrides=overrides).parameters
            @test !hasproperty(params, :base) && !hasproperty(params, :shift)
            return (top=params.top, other=params.other)
        end
        @test resolved() == (top=3.0, other=3.0)
        @test resolved((base=4.0,)) == (top=5.0, other=5.0)
        @test resolved((top=99.0,)) == (top=99.0, other=3.0)
        @test resolved((base=4.0, top=99.0)) == (top=99.0, other=5.0)
        @test_throws ArgumentError resolved((top=nothing,))
        for deps in ((; base=1), (:base, :base), (1,))
            @test_throws ArgumentError DerivedDefault(AddOneDefault(); deps)
        end
        with_parameters(; changes...) = Agate.ModelDefinition(;
            components=definition.components,
            processes=definition.processes,
            parameter_definitions=merge(definition.parameter_definitions, (; changes...)),
        )
        @test_throws ArgumentError construct(
            with_parameters(; base=ConstructionParameter(2.0; axes=:consumer))
        )
        test_construction_error(
            with_parameters(; base=ConstructionParameter(ByPFT(1.0))), "base", "vector"
        )
        for (dependency, fragment) in (
            (:missing, "undeclared parameter :missing"),
            (:other, "derived parameter :other"),
        )
            top = Parameter(DerivedDefault(AddOneDefault(); deps=(dependency,)))
            test_construction_error(with_parameters(; top), "parameter :top", fragment)
        end
    end
end

# One trait feeds two outputs; both selected traits feed :other. Reuse this
# fixture to check input override semantics, output overrides and ordering.
@testset "Active scalar construction traits" begin
    definition = derived_default_definition()
    for (T, overrides) in
        ((Float32, (;)), (Float64, (base=4.0,)), (Float32, (base=4.0, top=99.0)))
        bgc = construct(definition; scalar_type=T, parameter_overrides=overrides)
        baseline = bgc.parameters
        derived = active_parameters(bgc; shift=true, base=true)
        runtime = derived.runtime_parameters
        targets = hasproperty(overrides, :top) ? (:other,) : (:other, :top)
        @test derived.labels == ("shift", "base")
        @test runtime.labels == string.(targets)
        baseline_inputs = copy(derived.values)
        @test baseline_inputs == T[1, get(overrides, :base, 2.0)]
        input_values = T[2, 6]
        expected = Agate.Construction.construct(
            definition;
            scalar_type=T,
            parameter_overrides=merge(
                overrides, (base=input_values[2], shift=input_values[1])
            ),
        )
        p = realize_parameters(derived, input_values)
        @test p == T[getproperty(expected.parameters, name) for name in targets]
        @test derived.parameter_map(input_values) == p
        @test realize_parameters(derived, baseline_inputs) == runtime.values
        @test bgc.parameters == baseline
        @test eltype(p) === T
        if T === Float64
            # Input order: (shift, base); output order = (other, top).
            @test parameter_map_gradient(input_values, derived.parameter_map, [3.0, 2.0]) ≈
                [3.0, 5.0]
            for invalid in (input_values[1:1], [input_values; 0.0])
                @test_throws DimensionMismatch derived.parameter_map(invalid)
            end
        end
    end

    bgc = construct(definition)
    @test active_parameters(bgc; top=true).values == [3.0]
    @test realize_parameters(active_parameters(bgc; base=true), [4.0]) == [5.0, 5.0]
    for selection in ((missing=true,), (base=false,), (base=(:D,),), (base=true, top=true))
        @test_throws ArgumentError active_parameters(bgc; selection...)
    end
    fixed = construct(definition; parameter_overrides=(other=1.0,))
    @test_throws ArgumentError active_parameters(fixed; base=true, shift=true)
    fixed = construct(definition; parameter_overrides=(top=1.0, other=1.0))
    @test_throws ArgumentError active_parameters(fixed; base=true)

    # A runtime parameter may itself be an independent input of a derivation.
    direct_input = Agate.ModelDefinition(;
        components=definition.components,
        processes=merge(
            definition.processes,
            (;
                remineralization=Agate.Processes.Remineralization(
                    Agate.Processes.Linear();
                    sources=:D,
                    destination=:N,
                    bindings=(rate=(D=:base,),),
                ),
            ),
        ),
        parameter_definitions=(;
            base=Parameter(2.0),
            shift=definition.parameter_definitions.shift,
            other=definition.parameter_definitions.other,
        ),
    )
    live = construct(direct_input)
    active = active_parameters(live; base=true)
    @test realize_parameters(active, [4.0]) == [4.0, 5.0]
    @test_throws r":base.*nonnegative" realize_parameters(active, [-0.5])
    wrapped = Agate.Runtime.parameterized(live, nothing)
    @test_throws "original constructed model" active_parameters(wrapped; base=true)
    @test active_parameters(wrapped; other=true).values == [live.parameters.other]
    fixed = construct(direct_input; parameter_overrides=(other=live.parameters.other,))
    direct = active_parameters(fixed; base=true)
    @test_throws ArgumentError Agate.Runtime.parameterized(
        live, [4.0]; active_parameters=direct
    )
end

@testset "Active named SizeClass traits" begin
    base = direct_npz_definition()
    names = filter(!=(:specificity), keys(base.parameter_definitions))
    parameter_definitions = merge(
        NamedTuple{names}(base.parameter_definitions),
        (;
            preference_width=base.parameter_definitions.specificity,
            palatability_matrix=Parameter(
                DerivedDefault(
                    Agate.Parameters.AllometricPalatability(;
                        specificity=:preference_width
                    );
                    deps=(:optimum_predator_prey_ratio, :preference_width, :protection),
                ),
            ),
        ),
    )
    definition = Agate.ModelDefinition(;
        components=base.components, processes=base.processes, parameter_definitions
    )
    initial = (;
        optimum_predator_prey_ratio=(Z_1=8.0,),
        preference_width=(Z_1=0.4,),
        assimilation_efficiency=(Z_1=0.8,),
    )
    for T in (Float32, Float64), fixed in ((;), (palatability_matrix=fill(0.25, 1, 1),))
        overrides = merge(initial, fixed)
        selection = if isempty(fixed)
            (preference_width=true, assimilation_efficiency=true)
        else
            (assimilation_efficiency=true,)
        end
        bgc = construct(definition; scalar_type=T, parameter_overrides=overrides)
        derived = active_parameters(bgc; selection...)
        runtime = derived.runtime_parameters
        baseline = deepcopy(bgc.parameters)
        baseline_inputs = copy(derived.values)
        @test baseline_inputs == (isempty(fixed) ? T[0.4, 0.8] : T[0.8])
        @test derived.labels == map(name -> "$name.Z_1", keys(selection))
        targets = if isempty(fixed)
            (:assimilation_matrix, :palatability_matrix)
        else
            (:assimilation_matrix,)
        end
        @test runtime.labels == map(name -> "$(name)[Z_1, P_1]", targets)
        updates = if isempty(fixed)
            (preference_width=(Z_1=0.6,), assimilation_efficiency=(Z_1=0.5,))
        else
            (assimilation_efficiency=(Z_1=0.5,),)
        end
        expected = Agate.Construction.construct(
            definition; scalar_type=T, parameter_overrides=merge(overrides, updates)
        )
        input_values = isempty(fixed) ? T[0.6, 0.5] : T[0.5]
        p = realize_parameters(derived, input_values)
        @test p == T[only(getproperty(expected.parameters, name)) for name in targets]
        @test eltype(p) === T
        @test derived.parameter_map(input_values) == p
        # The predator-prey ratio is fixed. Width and assimilation still carry derivatives.
        jac = ForwardDiff.jacobian(x -> realize_parameters(derived, x), input_values)
        @test eltype(jac) === T
        @test jac ≈ ForwardDiff.jacobian(derived.parameter_map, input_values)
        @test jac[1, end] == one(T)
        if isempty(fixed)
            @test jac[2, 1] ≈ -log(T(5)) * p[2]
            protection = active_parameters(bgc; protection=true)
            slope = ForwardDiff.jacobian(protection.parameter_map, protection.values)
            @test only(slope) ≈ -only(bgc.parameters.palatability_matrix)
        end
        @test Agate.Runtime.parameterized(bgc, p; active_parameters=derived).parameters.palatability_matrix[
            1, 1
        ] == expected.parameters.palatability_matrix[1, 1]
        p .= 0
        @test realize_parameters(derived, baseline_inputs) == runtime.values
        @test bgc.parameters == baseline

        if T === Float64 && isempty(fixed)
            for invalid in (
                Float32.(input_values),
                Float64[],
                [input_values[1], 1.1],
                [input_values[1], NaN],
            )
                @test_throws ArgumentError realize_parameters(derived, invalid)
            end
            for selection in (
                (preference_width=false,),
                (preference_width=(:P_1,),),
                (preference_width=(:unknown,),),
                (preference_width=(:Z_1, :Z_1),),
                (preference_width=(),),
            )
                @test_throws ArgumentError active_parameters(bgc; selection...)
            end
            # Plan order: assimilation, palatability.
            gradient = parameter_map_gradient(
                baseline_inputs, derived.parameter_map, [3.0, 2.0]
            )
            @test gradient ≈ [-2log(5) * 5^(-baseline_inputs[1]), 3.0]

            # Check the same runtime map against an independently rebuilt RHS.
            u0 = [1.0, 0.1, 0.05]
            p = realize_parameters(derived, input_values)
            prob = Agate.Runtime.ode_problem(
                bgc, u0, (0.0, 1.0); p, active_parameters=derived, auxiliary=(PAR=100.0,)
            )
            reference = Agate.Runtime.ode_problem(
                expected, u0, (0.0, 1.0); auxiliary=(PAR=100.0,)
            )
            @test initial_rhs(prob) ≈ initial_rhs(reference)
        end
    end
end

@testset "Shared parameters across PFTs of one component" begin
    groups = (P=(Q=[4.0], P=(count=2,)),)
    function update(bgc, names...)
        active = active_parameters(bgc; maximum_growth_rate=Shared(names...))
        return realize_parameters(active, [0.2])
    end
    for provider in (ByPFT(0.5), ByComponent(0.5))
        bgc = construct(np_growth_definition(provider); plankton_pfts=groups)
        @test pfts(bgc).P == [:P_1, :P_2]
        @test component_entities(bgc, :P) == (:P_1, :P_2, :Q_1)
        @test update(bgc, :P) == fill(0.2, provider isa ByPFT ? 2 : 3)
        @test update(bgc, pfts(bgc).P...) == fill(0.2, 2)
        @test update(bgc, component_entities(bgc, :P)...) == fill(0.2, 3)
        @test_throws ArgumentError update(bgc, :P, :P_2)
    end
end

@testset "Consumer and resource traits in a derived interaction matrix" begin
    base = direct_npz_definition()
    efficiency(consumer, resource, shared) =
        consumer.traits.assimilation_efficiency * resource.traits.quality * shared.scale
    rule = DerivedDefault(
        InteractionMatrix(efficiency); deps=(:assimilation_efficiency, :quality, :scale)
    )
    function definition(quality)
        parameter_definitions = (;
            base.parameter_definitions...,
            assimilation_efficiency=ConstructionParameter(
                ByPFT(0.5; Ciliate=0.8); axes=:consumer
            ),
            quality,
            scale=ConstructionParameter(1.0),
            assimilation_matrix=Parameter(rule),
        )
        return Agate.ModelDefinition(;
            base.components, base.processes, parameter_definitions
        )
    end
    plankton_pfts = (P=(P=[1.0, 2.0], Q=[4.0]), Z=(Ciliate=[10.0], Copepod=[20.0]))
    ambiguous = definition(ConstructionParameter(1.0; axes=:plankton))
    test_construction_error(
        ambiguous, "assimilation_matrix", "quality", "plankton"; plankton_pfts
    )
    off_axis = definition(ConstructionParameter(ByPFT(1.0; Ciliate=0.5); axes=:resource))
    test_construction_error(off_axis, "quality", "Ciliate"; plankton_pfts)
    quality_law = AllometricParam((c, diameter) -> c.slope * diameter; slope=0.25)
    model = definition(ConstructionParameter(quality_law; axes=:resource))
    mixed = (plankton_pfts=(P=(P=(count=2,),), Z=(Ciliate=[10.0],)),)
    test_construction_error(
        model,
        "palatability_matrix",
        "diameter",
        "P_1";
        mixed...,
        parameter_overrides=(quality=[0.5, 0.5],),
    )
    fixed = (palatability_matrix=[0.5 0.5],)
    test_construction_error(
        model, "quality", "diameter", "P_1"; mixed..., parameter_overrides=fixed
    )
    supplied = (; fixed..., assimilation_matrix=[0.2 0.4])
    for overrides in (supplied, (; supplied..., quality=(P_1=0.25,)))
        bgc = construct(model; mixed..., parameter_overrides=overrides)
        @test bgc.parameters.assimilation_matrix == supplied.assimilation_matrix
        @test_throws r"quality.*no live" active_parameters(bgc; quality=true)
    end
    derived = construct(
        model; mixed..., parameter_overrides=(; fixed..., quality=[0.25, 0.5])
    )
    @test derived.parameters.assimilation_matrix == supplied.assimilation_matrix

    for T in (Float32, Float64)
        bgc = construct(model; plankton_pfts, scalar_type=T)
        @test bgc.parameters.assimilation_matrix == T[0.2 0.4 0.8; 0.125 0.25 0.5]
        slope = active_parameters(bgc; quality=(slope=true,))
        @test realize_parameters(slope, T[0.125]) ≈ slope.runtime_parameters.values ./ 2
        @test_throws ArgumentError active_parameters(bgc; quality=Shared(:P))
        uniform = construct(
            model;
            plankton_pfts,
            scalar_type=T,
            parameter_overrides=(quality=(P=0.5, Q=0.5),),
        )
        shared = active_parameters(uniform; quality=Shared(:P, :Q))
        @test shared.values == T[0.5]
        @test realize_parameters(shared, T[0.75]) ≈ T[0.6, 0.6, 0.6, 0.375, 0.375, 0.375]
        @test_throws ArgumentError active_parameters(uniform; quality=Shared(:P, :P_2))
        quality = active_parameters(bgc; quality=(:P_2,))
        @test realize_parameters(quality, T[0.75]) ≈ T[0.2, 0.6, 0.8, 0.125, 0.375, 0.5]
        jac = ForwardDiff.jacobian(quality.parameter_map, quality.values)
        @test eltype(jac) === T
        @test vec(jac) ≈ T[0, 0.8, 0, 0, 0.5, 0]
        scale = active_parameters(bgc; scale=true)
        @test vec(ForwardDiff.jacobian(scale.parameter_map, scale.values)) ≈
            scale.runtime_parameters.values
        @test_throws ArgumentError realize_parameters(scale, T[2])
        if T === Float64
            @test parameter_map_gradient(shared.values, shared.parameter_map, ones(6)) ≈
                [3.9]
            @test parameter_map_gradient(quality.values, quality.parameter_map, ones(6)) ≈
                [1.3]
        end
    end
end

# An external deriver uses its declared trait axes and prepares resource weights once.
# Its numerical kernel retains only immutable numeric data, not ModelLayout.
struct AsymmetricPalatability end

function prepare_default(::AsymmetricPalatability, _owner, layout, parameter)
    consumers, resources = parameter.storage_labels
    nconsumers = length(consumers)
    T = layout.scalar_type
    weights = T.(1:length(resources)) ./ T(100)
    unit = one(T)
    return params -> [
        params.specificity[i] *
        (unit + params.optimum_predator_prey_ratio[i] * weights[j]) *
        (unit - params.protection[j]) for i in 1:nconsumers, j in eachindex(weights)
    ]
end

# Exercise mixed scalar/matrix outputs and enough runtime entries to expose
# boxing from a long tuple map; two selected traits share the matrix output.
@testset "Enzyme parameter map with mixed parameter storage" begin
    npz, scalar = direct_npz_definition(), derived_default_definition()
    parameter_definitions = merge(
        npz.parameter_definitions,
        scalar.parameter_definitions,
        (;
            palatability_matrix=Parameter(
                DerivedDefault(
                    AsymmetricPalatability();
                    deps=(:specificity, :optimum_predator_prey_ratio, :protection),
                ),
            ),
        ),
    )
    definition = Agate.Processes.ModelDefinition(;
        components=merge(npz.components, scalar.components),
        processes=merge(npz.processes, scalar.processes),
        parameter_definitions,
    )
    pfts = (
        P=(P=[1.0, 1.5, 2.0, 3.0, 4.0, 6.0],), Z=(Z=[10.0, 15.0, 20.0, 30.0, 40.0, 60.0],)
    )
    for T in (Float32, Float64)
        bgc = Agate.Construction.construct(
            definition;
            plankton_pfts=pfts,
            scalar_type=T,
            parameter_overrides=(optimum_predator_prey_ratio=(Z_1=8.0,),),
        )
        matrix = bgc.parameters.palatability_matrix
        @test eltype(matrix) === T
        @test matrix[1, 1] ≈ T(0.324)
        @test matrix[1, 6] ≈ T(0.444)
        protected = Agate.Construction.construct(
            definition;
            plankton_pfts=pfts,
            scalar_type=T,
            parameter_overrides=(
                optimum_predator_prey_ratio=(Z_1=8.0,), protection=(P_1=0.25,)
            ),
        ).parameters.palatability_matrix
        @test protected[1, 1] ≈ T(0.243)
        @test protected[1, 2] ≈ matrix[1, 2]
        overridden = Agate.Construction.construct(
            definition;
            plankton_pfts=pfts,
            scalar_type=T,
            parameter_overrides=(palatability_matrix=T(0.2),),
        )
        @test all(==(T(0.2)), overridden.parameters.palatability_matrix)
    end
    bgc = construct(
        definition;
        plankton_pfts=pfts,
        parameter_overrides=(optimum_predator_prey_ratio=(Z_1=8.0,),),
    )
    derived = active_parameters(
        bgc; base=true, specificity=true, optimum_predator_prey_ratio=(:Z_1,)
    )
    @test derived.labels ==
        ("base", ("specificity.Z_$i" for i in 1:6)..., "optimum_predator_prey_ratio.Z_1")
    input_values = copy(derived.values)
    parameter_map = derived.parameter_map
    @test parameter_map(input_values) ==
        realize_parameters(derived, input_values) ==
        derived.runtime_parameters.values
    @test length(derived.runtime_parameters) == 38 # two scalars and a 6×6 matrix
    palatability = bgc.parameters.palatability_matrix
    @test size(palatability) == (6, 6)
    @test palatability[6, 1] ≈ 0.33
    changed = copy(input_values)
    changed[findfirst(==("specificity.Z_1"), derived.labels)] = 0.5
    @test derived.parameter_map(changed) != parameter_map(input_values)
    weights = collect(range(1.0, 2.0; length=length(derived.runtime_parameters)))
    gradient = parameter_map_gradient(input_values, parameter_map, weights)
    fd = input_finite_difference(
        t -> weighted_parameters(t, parameter_map, weights), input_values
    )
    @test all(abs.(fd) .> 1e-5)
    @test isapprox(gradient, fd; rtol=1e-6, atol=1e-8)
end

@testset "Mixed active inputs and allometric coefficients" begin
    base = npzd_definition()
    law = AllometricParam(PowerLaw(); prefactor=0.5, exponent=-0.15)
    parameter_definitions = merge(
        base.parameter_definitions, (; maximum_growth_rate=Parameter(law))
    )
    model = Agate.ModelDefinition(;
        components=base.components, processes=base.processes, parameter_definitions
    )
    selection = (;
        maximum_growth_rate=(; prefactor=true, exponent=true),
        optimum_predator_prey_ratio=true,
        protection=true,
        detritus_remineralization=true,
        maximum_predation_rate=(:Z_2,),
    )
    for (T, fixed) in ((Float64, (;)), (Float32, (; maximum_growth_rate=(; P_1=0.1))))
        base_bgc = construct(model; scalar_type=T, parameter_overrides=fixed)
        derived = active_parameters(base_bgc; selection...)
        @test derived.labels == (
            "maximum_growth_rate.prefactor",
            "maximum_growth_rate.exponent",
            "optimum_predator_prey_ratio.Z_1",
            "optimum_predator_prey_ratio.Z_2",
            "protection.P_1",
            "protection.P_2",
            "detritus_remineralization",
            "maximum_predation_rate.Z_2",
        )
        function reference(input_values)
            (
                growth_prefactor,
                growth_exponent,
                ratio1,
                ratio2,
                protection1,
                protection2,
                remineralization,
                predation_rate,
            ) = input_values
            growth = growth_prefactor .* (T(pi / 6) .* T[2, 10] .^ 3) .^ growth_exponent
            isempty(fixed) || (growth[1] = T(fixed.maximum_growth_rate.P_1))
            bgc = npzd_model(;
                scalar_type=T,
                parameters=(;
                    maximum_growth_rate=growth,
                    optimum_predator_prey_ratio=(; Z_1=ratio1, Z_2=ratio2),
                    protection=(; P_1=protection1, P_2=protection2),
                    detritus_remineralization=remineralization,
                    maximum_predation_rate=(; Z_2=predation_rate),
                ),
            )
            return Agate.Runtime.active_parameters(
                bgc;
                detritus_remineralization=true,
                maximum_growth_rate=isempty(fixed) ? (:P_1, :P_2) : (:P_2,),
                maximum_predation_rate=(:Z_2,),
                palatability_matrix=(
                    (:Z_1, :P_1), (:Z_1, :P_2), (:Z_2, :P_1), (:Z_2, :P_2)
                ),
            )
        end
        input_values = T[0.7, -0.2, 8.0, 9.0, 0.1, 0.2, 0.02, 0.1]
        expected = reference(input_values)
        parameter_map = derived.parameter_map
        p = realize_parameters(derived, input_values)
        @test derived.runtime_parameters.labels == expected.labels
        @test p ≈ expected.values
        @test parameter_map(input_values) == p
        @test parameter_map(derived.values) ≈ derived.runtime_parameters.values
        @test eltype(p) === T
        if T === Float64
            weights = collect(range(1.0, 2.0; length=length(expected)))
            fd = input_finite_difference(
                t -> sum(reference(t).values .* weights), input_values
            )
            forward = ForwardDiff.gradient(
                t -> sum(realize_parameters(derived, t) .* weights), input_values
            )
            @test isapprox(forward, fd; rtol=1e-6, atol=1e-8)
            gradient = parameter_map_gradient(input_values, parameter_map, weights)
            @test isapprox(gradient, fd; rtol=1e-6, atol=1e-8)
            tangent = only(
                Enzyme.autodiff(
                    Enzyme.set_runtime_activity(Enzyme.Forward),
                    Enzyme.Const(weighted_parameters),
                    Enzyme.Duplicated,
                    Enzyme.Duplicated(copy(input_values), ones(length(input_values))),
                    Enzyme.Const(parameter_map),
                    Enzyme.Const(weights),
                ),
            )
            @test isapprox(tangent, sum(fd); rtol=1e-6, atol=1e-8)
        else
            bgc = Agate.Runtime.parameterized(base_bgc, p; active_parameters=derived)
            @test bgc.parameters.maximum_growth_rate[1] == 0.1f0
        end
    end
    @testset "Group laws and fixed classes" begin
        pfts = (P=(A=[1.0], B=[2.0, 3.0], C=[4.0]),)
        flat = AllometricParam(PowerLaw(); prefactor=0.8, exponent=0.0)
        grouped = construct(
            np_growth_definition(ByPFT(law; B=flat));
            plankton_pfts=pfts,
            parameter_overrides=(maximum_growth_rate=(B_2=0.1,),),
        )
        active = active_parameters(
            grouped; maximum_growth_rate=(B=(prefactor=true,), prefactor=true)
        )
        @test active.labels ==
            ("maximum_growth_rate.B.prefactor", "maximum_growth_rate.prefactor")
        scale = (π / 6 .* [1, 4] .^ 3) .^ -0.15
        @test grouped.parameters.maximum_growth_rate ≈
            [0.5 * scale[1], 0.8, 0.1, 0.5 * scale[2]]
        x = [0.6, 0.2]
        @test realize_parameters(active, x) ≈ [0.2 * scale[1], 0.6, 0.2 * scale[2]]
        @test parameter_map_gradient(x, active.parameter_map, ones(3)) ≈ [1, sum(scale)]

        # A component trait follows every PFT even when none bears its name.
        split = construct(np_growth_definition(ByComponent(0; P=law)); plankton_pfts=pfts)
        component = active_parameters(split; maximum_growth_rate=(P=(exponent=true,),))
        @test realize_parameters(component, [0.0]) == fill(0.5, 4)
        @test_throws ArgumentError active_parameters(
            split; maximum_growth_rate=(B=(prefactor=true,),)
        )

        same = construct(np_growth_definition(ByComponent(0; P=0.5)); plankton_pfts=pfts)
        shared = active_parameters(same; maximum_growth_rate=Shared(:P))
        @test realize_parameters(shared, [0.2]) == fill(0.2, 4)
        other = construct(np_growth_definition(ByPFT(0.5)); plankton_pfts=pfts)
        @test_throws ArgumentError Agate.Runtime.parameterized(
            other, fill(0.2, 4); active_parameters=shared
        )
    end
    @testset "Standalone allometric coefficients" begin
        supplied = construct(
            np_growth_definition(NoDefault());
            parameter_overrides=(maximum_growth_rate=law,),
        )
        active = active_parameters(supplied; maximum_growth_rate=(exponent=true,))
        @test realize_parameters(active, [0.0]) == [0.5]

        # A user-defined law uses the same map as a built-in law.
        linear(c, diameter) = c.slope * diameter + c.intercept
        custom = AllometricParam(linear; slope=0.1, intercept=0.2)
        for T in (Float32, Float64)
            bgc = construct(
                model; scalar_type=T, parameter_overrides=(; maximum_growth_rate=custom)
            )
            active = active_parameters(bgc; maximum_growth_rate=(; slope=true))
            @test ForwardDiff.jacobian(active.parameter_map, active.values)[:, 1] ==
                T[2, 10]
            jac = ForwardDiff.jacobian(x -> realize_parameters(active, x), active.values)
            @test jac[:, 1] == T[2, 10]
        end

        partial = construct(
            model;
            plankton_pfts=(P=(A=[1.0, 1.5], P=[2.0, 10.0]),),
            parameter_overrides=(maximum_growth_rate=(A=0.2, P_1=0.1),),
        )
        @test partial.parameters.maximum_growth_rate[1:3] == [0.2, 0.2, 0.1]
        active = active_parameters(partial; maximum_growth_rate=(; exponent=true))
        @test active.runtime_parameters.labels == ("maximum_growth_rate.P_2",)
        @test active.parameter_map([0.0]) == realize_parameters(active, [0.0]) == [0.5]
        direct = active_parameters(partial; maximum_growth_rate=Shared(:A))
        @test realize_parameters(direct, [0.3]) == [0.3, 0.3]
        @test_throws ArgumentError realize_parameters(direct, [-0.3])
        @test_throws ArgumentError Agate.Runtime.parameterized(
            construct(model), [0.5]; active_parameters=active
        )
        @test_throws DimensionMismatch active.parameter_map([0.0, 0.0])
        @test_throws ArgumentError realize_parameters(active, [NaN])

        reversed = active_parameters(
            construct(model); maximum_growth_rate=(; exponent=true, prefactor=true)
        )
        values = [-0.2, 0.7]
        @test reversed.parameter_map(values) ≈ 0.7 .* (π / 6 .* [2, 10] .^ 3) .^ -0.2
    end
    bgc = construct(model)
    for selector in ((;), (; unknown=true), (; exponent=false))
        @test_throws ArgumentError active_parameters(bgc; maximum_growth_rate=selector)
    end
    for override in (0.1, (P=0.1,))
        fixed = construct(model; parameter_overrides=(maximum_growth_rate=override,))
        @test_throws ArgumentError active_parameters(
            fixed; maximum_growth_rate=(; prefactor=true)
        )
    end
end
