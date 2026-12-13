using Agate
using Enzyme
using Agate.Introspection: parameter_names
using Agate.Construction: active_traits, realize_trait_parameters
using Test
using Oceananigans.Architectures: GPU

import Agate.Parameters:
    DerivedDefault,
    ConstructionParameter,
    Parameter,
    DiameterIndexedVectorDefault,
    derive_default,
    prepare_default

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

function derived_default_definition()
    components = (
        D=Agate.Components.Pool(:nitrogen),
        E=Agate.Components.Pool(:nitrogen),
        N=Agate.Components.Pool(:nitrogen),
    )
    processes = (
        remineralization=Agate.Processes.Remineralization(
            Agate.Processes.LinearRemineralization();
            sources=:D,
            destination=:N,
            bindings=(rate=(D=:top,),),
        ),
        other_remineralization=Agate.Processes.Remineralization(
            Agate.Processes.LinearRemineralization();
            sources=:E,
            destination=:N,
            bindings=(rate=(E=:other,),),
        ),
    )
    parameters = (
        base=ConstructionParameter(2.0),
        shift=ConstructionParameter(1.0),
        top=Parameter(DerivedDefault(AddOneDefault(); deps=(:base,))),
        other=Parameter(DerivedDefault(AddTraitsDefault(); deps=(:base, :shift))),
    )
    return Agate.Processes.ModelDefinition(; components, processes, parameters)
end

@testset "Parameter definitions and derived defaults" begin
    @testset "Direct model" begin
        definitions = runtime_npz_definition().parameters
        bgc = runtime_npz_model(; grid=dummy_grid(Float32))

        @test all(name -> hasproperty(definitions, name), parameter_names(bgc))
    end

    @testset "Scalar overrides of indexed parameters" begin
        pfts = (P=(P=[1.0, 2.0, 3.0],), Z=(Z=[10.0, 20.0],))
        realized(overrides) = runtime_npz_model(;
            plankton_pfts=pfts, parameters=overrides, scalar_type=Float32
        ).parameters
        params = realized((;
            maximum_growth_rate=3e-5, palatability_matrix=0.4, assimilation_efficiency=0.6
        ))
        @test params == realized((;
            maximum_growth_rate=fill(3e-5, 3),
            palatability_matrix=fill(0.4, 2, 3),
            assimilation_efficiency=fill(0.6, 5),
        ))
        @test params.assimilation_matrix == fill(0.6f0, 2, 3)
        @test eltype(params.maximum_growth_rate) ===
            eltype(params.palatability_matrix) ===
            Float32

        for invalid in (
            (maximum_growth_rate=-1.0,),
            (maximum_growth_rate=true,),
            (maximum_growth_rate=[1.0],),
            (assimilation_matrix=1.1,),
            (palatability_matrix=fill(0.4, 3, 2),),
        )
            @test_throws ArgumentError realized(invalid)
        end
    end

    @testset "Derived default dependency resolution" begin
        definition = derived_default_definition()
        resolved_top(overrides=(;)) =
            Agate.Construction.construct(definition; parameter_overrides=overrides).parameters.top

        @test resolved_top() == 3.0
        @test resolved_top((base=4.0,)) == 5.0
        @test resolved_top((top=99.0,)) == 99.0
        @test resolved_top((base=4.0, top=99.0)) == 99.0
        @test_throws ArgumentError resolved_top((top=nothing,))
        @test !hasproperty(Agate.Construction.construct(definition).parameters, :base)
        for axis in (0, -1, true)
            @test_throws ArgumentError DerivedDefault(AddOneDefault(); deps=(; base=axis))
        end
        invalid_default = DerivedDefault(AddOneDefault(); deps=(; base=1))
        invalid = Agate.ModelDefinition(;
            components=definition.components,
            processes=definition.processes,
            parameters=merge(definition.parameters, (; top=Parameter(invalid_default))),
        )
        @test_throws ArgumentError Agate.Construction.construct(invalid)
    end
end

# Differentiate a weighted runtime vector without compiling an ODE adjoint.
function weighted_trait_parameters(tau, parameter_map, weights)
    p = parameter_map(tau)
    total = zero(eltype(tau))
    for i in eachindex(p, weights)
        total += p[i] * weights[i]
    end
    return total
end

function trait_map_gradient(tau, parameter_map, weights)
    gradient = zeros(eltype(tau), length(tau))
    Enzyme.autodiff(
        Enzyme.set_runtime_activity(Enzyme.Reverse),
        Enzyme.Const(weighted_trait_parameters),
        Enzyme.Active,
        Enzyme.Duplicated(copy(tau), gradient),
        Enzyme.Const(parameter_map),
        Enzyme.Const(weights),
    )
    return gradient
end

function trait_finite_difference(f, tau; h=1e-5)
    return map(eachindex(tau)) do i
        plus, minus = copy(tau), copy(tau)
        plus[i] += h
        minus[i] -= h
        return (f(plus) - f(minus)) / (2h)
    end
end

# One trait feeds two outputs; both selected traits feed :other. Reuse this
# fixture to check input override semantics, output overrides and ordering.
@testset "Active scalar construction traits" begin
    definition = derived_default_definition()
    for (T, overrides) in
        ((Float32, (;)), (Float64, (base=4.0,)), (Float32, (base=4.0, top=99.0)))
        traits = active_traits(
            definition;
            scalar_type=T,
            parameter_overrides=overrides,
            trait_selection=(shift=true, base=true),
        )
        active = traits.active_parameters
        targets = hasproperty(overrides, :top) ? (:other,) : (:other, :top)
        @test traits.labels == ("shift", "base")
        @test active.labels == string.(targets)
        @test traits.explicit_override_keys == keys(overrides)
        tau0 = copy(traits.values)
        @test tau0 == T[1, get(overrides, :base, 2.0)]
        tau = T[2, 6]
        expected = Agate.Construction.construct(
            definition;
            scalar_type=T,
            parameter_overrides=merge(overrides, (base=tau[2], shift=tau[1])),
        )
        p = realize_trait_parameters(traits, tau)
        @test p == T[getproperty(expected.parameters, name) for name in targets]
        @test traits.parameter_map(tau) == p
        @test realize_trait_parameters(traits, tau0) == active.values
        @test traits.bgc.parameters == Agate.Construction.construct(
            definition; scalar_type=T, parameter_overrides=overrides
        ).parameters
        @test eltype(p) === T
        if T === Float64
            # tau = (shift, base); output order = (other, top).
            @test trait_map_gradient(tau, traits.parameter_map, [3.0, 2.0]) ≈ [3.0, 5.0]
            for invalid in (tau[1:1], [tau; 0.0])
                @test_throws DimensionMismatch traits.parameter_map(invalid)
            end
        end
    end

    for options in (
        (build_manifest=true,),
        (derivation_owner=definition,),
        (manifest_family=nothing,),
        (model_settings=(;),),
    )
        @test_throws MethodError active_traits(
            definition; trait_selection=(base=true,), options...
        )
    end

    # The architecture guard runs before allocating any device storage.
    arch = GPU(nothing)
    for options in ((; arch), (; grid=dummy_grid(Float64; arch)))
        @test_throws ArgumentError active_traits(
            definition; trait_selection=(base=true,), options...
        )
    end
    for selection in ((;), (missing=true,), (top=true,), (base=false,), (base=(:D,),))
        @test_throws ArgumentError active_traits(definition; trait_selection=selection)
    end
    @test_throws ArgumentError active_traits(
        definition;
        trait_selection=(base=true, shift=true),
        parameter_overrides=(other=1.0,),
    ) # :shift has no live output
    @test_throws ArgumentError active_traits(
        definition; trait_selection=(base=true,), parameter_overrides=(top=1.0, other=1.0)
    )
end

@testset "Active named SizeClass traits" begin
    base = direct_npz_definition()
    names = filter(!=(:specificity), keys(base.parameters))
    parameters = merge(
        NamedTuple{names}(base.parameters),
        (;
            preference_width=base.parameters.specificity,
            palatability_matrix=Parameter(
                DerivedDefault(
                    Agate.Parameters.AllometricPalatability(;
                        specificity=:preference_width
                    );
                    deps=(;
                        optimum_predator_prey_ratio=1, preference_width=1, protection=2
                    ),
                ),
            ),
        ),
    )
    definition = Agate.ModelDefinition(;
        components=base.components, processes=base.processes, parameters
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
        traits = active_traits(
            definition;
            scalar_type=T,
            parameter_overrides=overrides,
            trait_selection=selection,
        )
        active = traits.active_parameters
        baseline = deepcopy(traits.bgc.parameters)
        tau0 = copy(traits.values)
        @test tau0 == (isempty(fixed) ? T[0.4, 0.8] : T[0.8])
        @test traits.labels == map(name -> "$name.Z_1", keys(selection))
        targets = if isempty(fixed)
            (:assimilation_matrix, :palatability_matrix)
        else
            (:assimilation_matrix,)
        end
        @test active.labels == map(name -> "$(name)[Z_1, P_1]", targets)
        updates = if isempty(fixed)
            (preference_width=(Z_1=0.6,), assimilation_efficiency=(Z_1=0.5,))
        else
            (assimilation_efficiency=(Z_1=0.5,),)
        end
        expected = Agate.Construction.construct(
            definition; scalar_type=T, parameter_overrides=merge(overrides, updates)
        )
        tau = isempty(fixed) ? T[0.6, 0.5] : T[0.5]
        p = realize_trait_parameters(traits, tau)
        @test p == T[only(getproperty(expected.parameters, name)) for name in targets]
        @test eltype(p) === T
        @test traits.parameter_map(tau) == p
        @test Agate.Runtime.parameterized(traits.bgc, p; active_parameters=active).parameters.palatability_matrix[
            1, 1
        ] == expected.parameters.palatability_matrix[1, 1]
        p .= 0
        @test realize_trait_parameters(traits, tau0) == active.values
        @test traits.bgc.parameters == baseline

        if T === Float64 && isempty(fixed)
            for invalid in (Float32.(tau), Float64[], [tau[1], 1.1], [tau[1], NaN])
                @test_throws ArgumentError realize_trait_parameters(traits, invalid)
            end
            for selection in (
                (preference_width=false,),
                (preference_width=(:P_1,),),
                (preference_width=(:unknown,),),
                (preference_width=(:Z_1, :Z_1),),
                (preference_width=(),),
            )
                @test_throws ArgumentError active_traits(
                    definition; trait_selection=selection
                )
            end
            # Plan order: assimilation, palatability.
            gradient = trait_map_gradient(tau0, traits.parameter_map, [3.0, 2.0])
            @test gradient ≈ [-2log(5) * 5^(-tau0[1]), 3.0]

            # Check the same runtime map against an independently rebuilt RHS.
            u0 = [1.0, 0.1, 0.05]
            p = realize_trait_parameters(traits, tau)
            prob = Agate.Runtime.ode_problem(
                traits.bgc,
                u0,
                (0.0, 1.0);
                p,
                active_parameters=active,
                auxiliary=(PAR=100.0,),
            )
            reference = Agate.Runtime.ode_problem(
                expected, u0, (0.0, 1.0); auxiliary=(PAR=100.0,)
            )
            du, du_ref = similar(u0), similar(u0)
            prob.f(du, u0, p, 0.0)
            reference.f(du_ref, u0, reference.p, 0.0)
            @test du ≈ du_ref
        end
    end
end

# An external deriver prepares consumer indices and resource weights once.
# Its numerical kernel retains only immutable numeric data, not ModelLayout.
struct AsymmetricPalatability end

function prepare_default(::AsymmetricPalatability, _owner, layout, parameter)
    consumers, resources = parameter.storage_labels
    entity_indices(labels) =
        map(name -> something(findfirst(==(name), layout.size_classes)), labels)
    consumer_indices = entity_indices(consumers)
    resource_indices = entity_indices(resources)
    T = layout.scalar_type
    weights = T.(1:length(resources)) ./ T(100)
    unit = one(T)
    return params -> [
        params.specificity[i] *
        (unit + params.optimum_predator_prey_ratio[i] * weights[j]) *
        (unit - params.protection[resource_indices[j]]) for
        i in consumer_indices, j in eachindex(weights)
    ]
end

# Exercise mixed scalar/matrix outputs and enough runtime entries to expose
# boxing from a long tuple map; two selected traits share the matrix output.
@testset "Enzyme trait map with mixed parameter storage" begin
    npz, scalar = direct_npz_definition(), derived_default_definition()
    parameters = merge(
        npz.parameters,
        scalar.parameters,
        (;
            palatability_matrix=Parameter(
                DerivedDefault(
                    AsymmetricPalatability();
                    deps=(; specificity=1, optimum_predator_prey_ratio=1, protection=2),
                ),
            ),
        ),
    )
    definition = Agate.Processes.ModelDefinition(;
        components=merge(npz.components, scalar.components),
        processes=merge(npz.processes, scalar.processes),
        parameters,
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
    traits = active_traits(
        definition;
        plankton_pfts=pfts,
        parameter_overrides=(optimum_predator_prey_ratio=(Z_1=8.0,),),
        trait_selection=(base=true, specificity=true, optimum_predator_prey_ratio=(:Z_1,)),
    )
    @test traits.labels ==
        ("base", ("specificity.Z_$i" for i in 1:6)..., "optimum_predator_prey_ratio.Z_1")
    tau = copy(traits.values)
    f = traits.parameter_map
    @test f(tau) == realize_trait_parameters(traits, tau) == traits.active_parameters.values
    @test length(traits.active_parameters) == 38 # two scalars and a 6×6 matrix
    palatability = traits.bgc.parameters.palatability_matrix
    @test size(palatability) == (6, 6)
    @test palatability[1, 1] ≈ 0.324
    @test palatability[1, 6] ≈ 0.444
    @test palatability[6, 1] ≈ 0.33
    changed = copy(tau)
    changed[findfirst(==("specificity.Z_1"), traits.labels)] = 0.5
    @test traits.parameter_map(changed) != f(tau)
    weights = collect(range(1.0, 2.0; length=length(traits.active_parameters)))
    gradient = trait_map_gradient(tau, f, weights)
    fd = trait_finite_difference(t -> weighted_trait_parameters(t, f, weights), tau)
    @test all(abs.(fd) .> 1e-5)
    @test isapprox(gradient, fd; rtol=1e-6, atol=1e-8)
end

@testset "Mixed scientific inputs and allometric coefficients" begin
    base = runtime_npz_definition()
    law = AllometricParam(PowerLaw(); prefactor=0.5, exponent=-0.15)
    parameters = merge(
        base.parameters,
        (; maximum_growth_rate=Parameter(DiameterIndexedVectorDefault(law; default=0))),
    )
    model = Agate.ModelDefinition(;
        components=base.components, processes=base.processes, parameters
    )
    selection = (;
        maximum_growth_rate=(; prefactor=true, exponent=true),
        optimum_predator_prey_ratio=true,
        protection=true,
        detritus_remineralization=true,
        maximum_predation_rate=(:Z_2,),
    )
    for (T, fixed) in ((Float64, (;)), (Float32, (; maximum_growth_rate=(; P_1=0.1))))
        traits = active_traits(
            model; scalar_type=T, parameter_overrides=fixed, trait_selection=selection
        )
        @test traits.labels == (
            "maximum_growth_rate.prefactor",
            "maximum_growth_rate.exponent",
            "optimum_predator_prey_ratio.Z_1",
            "optimum_predator_prey_ratio.Z_2",
            "protection.P_1",
            "protection.P_2",
            "detritus_remineralization",
            "maximum_predation_rate.Z_2",
        )
        function reference(tau)
            a, b, ratio1, ratio2, protection1, protection2, remin, predation = tau
            growth = a .* (T(pi / 6) .* T[2, 10] .^ 3) .^ b
            isempty(fixed) || (growth[1] = T(fixed.maximum_growth_rate.P_1))
            bgc = runtime_npz_model(;
                scalar_type=T,
                parameters=(;
                    maximum_growth_rate=growth,
                    optimum_predator_prey_ratio=(; Z_1=ratio1, Z_2=ratio2),
                    protection=(; P_1=protection1, P_2=protection2),
                    detritus_remineralization=remin,
                    maximum_predation_rate=(; Z_2=predation),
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
        tau = T[0.7, -0.2, 8.0, 9.0, 0.1, 0.2, 0.02, 0.1]
        expected = reference(tau)
        f = traits.parameter_map
        p = realize_trait_parameters(traits, tau)
        @test traits.active_parameters.labels == expected.labels
        @test p ≈ expected.values
        @test f(tau) == p
        @test f(traits.values) ≈ traits.active_parameters.values
        @test eltype(p) === T
        if T === Float64
            weights = collect(range(1.0, 2.0; length=length(expected)))
            fd = trait_finite_difference(t -> sum(reference(t).values .* weights), tau)
            @test isapprox(trait_map_gradient(tau, f, weights), fd; rtol=1e-6, atol=1e-8)
            tangent = only(
                Enzyme.autodiff(
                    Enzyme.set_runtime_activity(Enzyme.Forward),
                    Enzyme.Const(weighted_trait_parameters),
                    Enzyme.Duplicated,
                    Enzyme.Duplicated(copy(tau), ones(length(tau))),
                    Enzyme.Const(f),
                    Enzyme.Const(weights),
                ),
            )
            @test isapprox(tangent, sum(fd); rtol=1e-6, atol=1e-8)
        else
            bgc = Agate.Runtime.parameterized(
                traits.bgc, p; active_parameters=traits.active_parameters
            )
            @test bgc.parameters.maximum_growth_rate[1] == 0.1f0
        end
    end
    for selector in ((;), (; unknown=true), (; exponent=false))
        @test_throws ArgumentError active_traits(
            model; trait_selection=(; maximum_growth_rate=selector)
        )
    end
    @test_throws ArgumentError active_traits(
        model;
        parameter_overrides=(; maximum_growth_rate=0.1),
        trait_selection=(; maximum_growth_rate=(; prefactor=true)),
    )
end
