using Agate
using Agate.Construction:
    construct,
    construct_plus_recipe,
    construct_plus_manifest,
    capture_model_recipe,
    active_traits,
    encode_recipe,
    decode_recipe,
    plankton_realization
using Agate.Introspection: model_settings
using ForwardDiff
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

@testset "Generic named formulations, recipes, and AD" begin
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

    # Float precision and active-parameter differentiation reuse the runtime path.
    alternative32, recipe32 = construct_plus_recipe(
        family, :alternative; plankton_pfts=pfts, scalar_type=Float32
    )
    @test model_settings(alternative32).carbon_ratio == 7.0f0
    @test eltype(alternative32.parameters.additional_mortality) == Float32
    @test encode_recipe(recipe32) == encoded
    traits = active_traits(family, recipe; trait_selection=(specificity=(:Z_1,),))
    @test traits.bgc.parameters == alternative.parameters
    @test length(traits.values) == 1

    active = Agate.Runtime.active_parameters(alternative; maximum_growth_rate=(:P_1,))
    sensitivity(mu) =
        Agate.Runtime.parameterized(alternative, [mu]; active_parameters=active)(
            Val(:P_1), runtime_npz_args()...
        )
    derivative = ForwardDiff.derivative(sensitivity, 2e-5)
    @test isfinite(derivative) && !iszero(derivative)
end
