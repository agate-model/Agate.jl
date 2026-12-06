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
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Test

# Reuse the existing TestNPZFamily fixture; only the scientific differences live here.
struct AlternativeNPZFamily <: Agate.ModelFamilies.AbstractModelFamily end
function Agate.ModelFamilies.select_formulation(::TestNPZFamily, ::Val{:alternative})
    return AlternativeNPZFamily()
end
Agate.Construction.family_id(::AlternativeNPZFamily) = :TestNPZ
function Agate.ModelFamilies.plankton_roles(::AlternativeNPZFamily)
    return (phytoplankton=:P, zooplankton=:Z)
end
function Agate.ModelFamilies.default_components(::AlternativeNPZFamily)
    return Agate.ModelFamilies.default_components(TestNPZFamily())
end
function Agate.ModelFamilies.default_processes(::AlternativeNPZFamily)
    return merge(
        Agate.ModelFamilies.default_processes(TestNPZFamily()),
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
Agate.ModelFamilies.select_formulation(::TestNPZFamily, ::Val{:wrong}) = WrongNPZFamily()
Agate.ModelFamilies.select_formulation(::TestNPZFamily, ::Val{:invalid}) = nothing

@testset "Generic named formulations and recipes" begin
    family = TestNPZFamily()
    pfts = (P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],))
    default, default_recipe = construct_plus_recipe(family; plankton_pfts=pfts)
    alternative, recipe = construct_plus_recipe(family, :alternative; plankton_pfts=pfts)

    @test recipe.family == default_recipe.family == :TestNPZ
    @test (default_recipe.formulation, recipe.formulation) == (:default, :alternative)
    @test !hasproperty(default.parameters, :additional_mortality)
    @test alternative.parameters.additional_mortality == fill(2e-5, 2)
    @test model_settings(alternative).carbon_ratio == 7.0
    @test alternative(Val(:P_1), runtime_npz_args()...) <
        default(Val(:P_1), runtime_npz_args()...)
    @test construct(family; formulation=:alternative, plankton_pfts=pfts).parameters ==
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
    @test_throws r"unknown model formulation" construct(
        family, :missing; plankton_pfts=pfts
    )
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
        formulation=:alternative,
        plankton_pfts=plankton_realization(
            family, size_structure; formulation=:alternative
        ),
    )
    encoded = encode_recipe(recipe)
    @test encoded["formulation"] == "alternative"
    @test encoded["content_hash"] != encode_recipe(default_recipe)["content_hash"]
    @test decode_recipe(encoded) == recipe
    @test construct(family, decode_recipe(encoded)).parameters == alternative.parameters
    changed = deepcopy(encoded)
    changed["formulation"] = "default"
    @test_throws r"content_hash" decode_recipe(changed)
end

@testset "Optional named-family PFT normalization" begin
    family = TestNPZFamily()
    roles = (phytoplankton=(small=[2.0], large=0), zooplankton=(Z=0,))
    pfts = plankton_realization(family, roles; formulation=:alternative)
    @test keys(pfts.P) == (:small,)
    @test pfts.P.small.diameters == [2.0]
    @test isempty(pfts.Z)
    @test required_biogeochemical_tracers(
        construct(family; formulation=:alternative, plankton_pfts=pfts)
    ) == (:N, :D, :small_1)

    singleton = plankton_realization(
        family, (phytoplankton=(single=[4.0],), zooplankton=(;)); formulation=:alternative
    )
    @test keys(singleton.P) == (:single,)
    @test required_biogeochemical_tracers(
        construct(family; formulation=:alternative, plankton_pfts=singleton)
    ) == (:N, :D, :single_1)
    # Named families use the shared PFT validator tested in test_layout_indices.
    for invalid in (nothing, 1)
        @test_throws ArgumentError plankton_realization(
            family,
            (phytoplankton=(single=invalid,), zooplankton=(;));
            formulation=:alternative,
        )
    end
end
