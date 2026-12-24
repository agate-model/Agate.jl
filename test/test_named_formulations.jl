using Agate
using Agate.Construction:
    construct,
    construct_plus_recipe,
    construct_plus_manifest,
    capture_model_recipe,
    encode_recipe,
    decode_recipe,
    plankton_realization
using Agate.Introspection: model_settings
using Agate.Parameters: ByPFT, Parameter
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Test

# Reuse the existing TestNPZFamily fixture; only the scientific differences live here.
struct AlternativeNPZFamily <: Agate.ModelFamilies.AbstractModelFamily end
function Agate.ModelFamilies.select_variant(::TestNPZFamily, ::Val{:alternative})
    return AlternativeNPZFamily()
end
Agate.Construction.family_id(::AlternativeNPZFamily) = :TestNPZ
function Agate.ModelFamilies.plankton_roles(::AlternativeNPZFamily)
    return (phytoplankton=:P, zooplankton=:Z)
end
function Agate.ModelFamilies.component_definitions(::AlternativeNPZFamily)
    return Agate.ModelFamilies.component_definitions(TestNPZFamily())
end
function Agate.ModelFamilies.process_definitions(::AlternativeNPZFamily)
    return merge(
        Agate.ModelFamilies.process_definitions(TestNPZFamily()),
        (
            mortality=Agate.Processes.Mortality(
                Agate.Processes.LinearMortality();
                plankton=:P,
                bindings=(rate=:additional_mortality,),
                products=:D,
            ),
        ),
    )
end
function Agate.Parameters.parameter_definitions(::AlternativeNPZFamily)
    return merge(
        Agate.Parameters.parameter_definitions(TestNPZFamily()),
        (additional_mortality=Agate.Parameters.Parameter(2e-5),),
    )
end
function Agate.ModelFamilies.setting_definitions(::AlternativeNPZFamily)
    return (carbon_ratio=Agate.ModelFamilies.ModelSetting(7.0; domain=:positive),)
end

# Invalid providers must be rejected before Agate attempts to compile them.
struct WrongNPZFamily <: Agate.ModelFamilies.AbstractModelFamily end
Agate.Construction.family_id(::WrongNPZFamily) = :WrongFamily
Agate.ModelFamilies.select_variant(::TestNPZFamily, ::Val{:wrong}) = WrongNPZFamily()
Agate.ModelFamilies.select_variant(::TestNPZFamily, ::Val{:invalid}) = nothing

@testset "Generic named variants and recipes" begin
    family = TestNPZFamily()
    pfts = (P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],))
    default, default_recipe = construct_plus_recipe(family; plankton_pfts=pfts)
    alternative, recipe = construct_plus_recipe(family, :alternative; plankton_pfts=pfts)

    @test recipe.family == default_recipe.family == :TestNPZ
    @test (default_recipe.variant, recipe.variant) == (:default, :alternative)
    @test !hasproperty(default.parameters, :additional_mortality)
    @test alternative.parameters.additional_mortality == fill(2e-5, 2)
    @test model_settings(alternative).carbon_ratio == 7.0
    @test construct(family; variant=:alternative, plankton_pfts=pfts).parameters ==
        alternative.parameters

    # The same override/validation path applies to each named provider.
    configured, configured_recipe = construct_plus_recipe(
        family,
        :alternative;
        plankton_pfts=pfts,
        parameter_overrides=(additional_mortality=3e-5,),
        setting_overrides=(carbon_ratio=8.0,),
    )
    @test configured.parameters.additional_mortality == fill(3e-5, 2)
    @test construct_plus_manifest(family, configured_recipe)[2].settings ==
        (carbon_ratio=8.0,)
    @test construct(family, configured_recipe).parameters == configured.parameters
    @test_throws r"unknown model variant" construct(family, :missing; plankton_pfts=pfts)
    @test_throws r"model setting :carbon_ratio" construct(
        family, :alternative; plankton_pfts=pfts, setting_overrides=(carbon_ratio=0.0,)
    )
    @test_throws r"unknown model setting" construct(
        family, :alternative; plankton_pfts=pfts, setting_overrides=(unknown=1.0,)
    )
    @test_throws r"must retain the model family_id" construct(
        family, :wrong; plankton_pfts=pfts
    )
    @test_throws r"must return an AbstractModelFamily" construct(
        family, :invalid; plankton_pfts=pfts
    )

    # Named selection survives canonical PFT realization, serialization, and replay.
    size_structure = (phytoplankton=(P=[2.0, 10.0],), zooplankton=(Z=[20.0, 100.0],))
    @test recipe == capture_model_recipe(
        family;
        variant=:alternative,
        plankton_pfts=plankton_realization(family, size_structure; variant=:alternative),
    )
    encoded = encode_recipe(recipe)
    @test encoded["formulation"] == "alternative"
    @test encoded["content_hash"] != encode_recipe(default_recipe)["content_hash"]
    decoded = decode_recipe(encoded)
    @test decoded == recipe
    replayed = construct(family, decoded)
    @test replayed.parameters == alternative.parameters

    # Extra mortality transfers each class's loss to detritus, including after replay.
    state = (; npzd_state()..., P_2=0.04)
    auxiliary = (PAR=100.0,)
    base = model_tendencies(default, state; auxiliary)
    expected = (;
        base...,
        P_1=base.P_1 - 2e-5 * state.P_1,
        P_2=base.P_2 - 2e-5 * state.P_2,
        D=base.D + 2e-5 * (state.P_1 + state.P_2),
    )
    for model in (alternative, replayed)
        test_tendencies(model, state, expected; auxiliary)
    end
    changed = deepcopy(encoded)
    changed["formulation"] = "default"
    @test_throws r"content_hash" decode_recipe(changed)
end

@testset "Optional named-family PFT normalization" begin
    family = TestNPZFamily()
    roles = (phytoplankton=(small=[2.0], large=0), zooplankton=0)
    pfts = plankton_realization(family, roles; variant=:alternative)
    @test pfts.P.small == [2.0]
    @test pfts.Z === 0
    resolved =
        capture_model_recipe(family; variant=:alternative, plankton_pfts=pfts).plankton_pfts
    @test keys(resolved.P) == (:small,)
    @test resolved.P.small.diameters == [2.0]
    @test isempty(resolved.Z)
    @test required_biogeochemical_tracers(
        construct(family; variant=:alternative, plankton_pfts=pfts)
    ) == (:N, :D, :small_1)

    singleton = plankton_realization(
        family, (phytoplankton=(single=[4.0],), zooplankton=0); variant=:alternative
    )
    @test required_biogeochemical_tracers(
        construct(family; variant=:alternative, plankton_pfts=singleton)
    ) == (:N, :D, :single_1)
    # The role adapter translates user-facing names; construction validates inputs.
    for invalid in (nothing, 1)
        @test_throws ArgumentError capture_model_recipe(
            family;
            variant=:alternative,
            plankton_pfts=plankton_realization(
                family,
                (phytoplankton=(single=invalid,), zooplankton=0);
                variant=:alternative,
            ),
        )
    end
end

# Family-defined named PFT defaults exercise three-way override semantics:
# omission inherits, `0` removes, and explicit diameters replace one PFT.
struct DefaultPFTNPZFamily <: Agate.ModelFamilies.AbstractModelFamily end
Agate.Construction.family_id(::DefaultPFTNPZFamily) = :DefaultPFTNPZ
function Agate.ModelFamilies.component_definitions(::DefaultPFTNPZFamily)
    return Agate.ModelFamilies.component_definitions(TestNPZFamily())
end
function Agate.ModelFamilies.process_definitions(::DefaultPFTNPZFamily)
    return Agate.ModelFamilies.process_definitions(TestNPZFamily())
end
function Agate.Parameters.parameter_definitions(::DefaultPFTNPZFamily)
    return (;
        Agate.Parameters.parameter_definitions(TestNPZFamily())...,
        maximum_growth_rate=Parameter(ByPFT(2e-5; large=3e-5)),
    )
end
function Agate.ModelFamilies.default_plankton_pfts(::DefaultPFTNPZFamily)
    return (P=(small=[2.0], large=[10.0]), Z=(grazer=[20.0],))
end
function Agate.ModelFamilies.plankton_roles(::DefaultPFTNPZFamily)
    return (phytoplankton=:P, zooplankton=:Z)
end

@testset "Named PFT defaults, partial overrides, and recipe replay" begin
    family = DefaultPFTNPZFamily()
    baseline = capture_model_recipe(family; plankton_pfts=(;))
    @test keys(baseline.plankton_pfts.P) == (:large, :small)
    @test keys(baseline.plankton_pfts.Z) == (:grazer,)
    @test capture_model_recipe(family; plankton_pfts=(P=(;), Z=(;))) == baseline

    partial = capture_model_recipe(family; plankton_pfts=(; P=(; small=[4.0])))
    @test partial.plankton_pfts.P.small.diameters == [4.0]
    @test partial.plankton_pfts.P.large.diameters ==
        baseline.plankton_pfts.P.large.diameters
    @test partial.plankton_pfts.Z.grazer.diameters ==
        baseline.plankton_pfts.Z.grazer.diameters
    @test capture_model_recipe(
        family;
        plankton_pfts=plankton_realization(family, (; phytoplankton=(; small=[4.0]))),
    ) == partial

    removed = capture_model_recipe(family; plankton_pfts=(; P=(; large=0)))
    @test keys(removed.plankton_pfts.P) == (:small,)
    @test removed.plankton_pfts.Z.grazer.diameters ==
        baseline.plankton_pfts.Z.grazer.diameters
    reduced = construct(family, removed)
    @test required_biogeochemical_tracers(reduced) == (:N, :D, :small_1, :grazer_1)
    @test reduced.parameters.maximum_growth_rate == [2e-5]
    large = AllometricParam(PowerLaw(); prefactor=5e-5, exponent=0.0)
    resized, recipe = construct_plus_recipe(
        family;
        plankton_pfts=(P=(large=[8.0, 10.0, 12.0],),),
        parameter_overrides=(maximum_growth_rate=(large_2=4e-5, large=large),),
    )
    @test resized.parameters.maximum_growth_rate == [5e-5, 4e-5, 5e-5, 2e-5]
    @test construct(family, decode_recipe(encode_recipe(recipe))).parameters ==
        resized.parameters
    @test_throws ArgumentError construct(
        family;
        plankton_pfts=(P=(large=0,),),
        parameter_overrides=(maximum_growth_rate=(large=5e-5,),),
    )
    uniform = construct(family; parameter_overrides=(maximum_growth_rate=2e-5,))
    @test uniform.parameters.maximum_growth_rate == [2e-5, 2e-5]

    no_z = capture_model_recipe(family; plankton_pfts=(; Z=0))
    @test isempty(no_z.plankton_pfts.Z)
    no_z_model = construct(family, no_z)
    @test no_z_model.parameters.maximum_growth_rate == [3e-5, 2e-5]
    @test required_biogeochemical_tracers(no_z_model) == (:N, :D, :large_1, :small_1)
    @test required_biogeochemical_tracers(construct(family; plankton_pfts=(; Z=0))) ==
        required_biogeochemical_tracers(construct(family, no_z))
    @test decode_recipe(encode_recipe(no_z)) == no_z
    @test construct(family, decode_recipe(encode_recipe(no_z))).parameters ==
        no_z_model.parameters
    @test isempty(capture_model_recipe(family; plankton_pfts=(P=0, Z=0)).plankton_pfts.P)
    @test_throws ArgumentError capture_model_recipe(family; plankton_pfts=(unknown=0,))
end
