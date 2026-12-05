using Agate
using Agate.Construction:
    construct, construct_plus_recipe, construct_plus_manifest, capture_model_recipe,
    active_traits, encode_recipe, decode_recipe, plankton_realization
using Agate.Introspection: model_settings
using ForwardDiff
using Test

# The provider owns the scientific choices. Agate only selects the provider and
# runs the same definition, setting, recipe, and AD machinery for each variant.
struct FormulationTestFamily{F} <: Agate.ModelFamilies.AbstractModelFamily end
FormulationTestFamily() = FormulationTestFamily{:default}()

Agate.Construction.family_id(::FormulationTestFamily) = :FormulationTest
Agate.ModelFamilies.plankton_roles(::FormulationTestFamily) =
    (phytoplankton=:P, zooplankton=:Z)
Agate.ModelFamilies.select_formulation(::FormulationTestFamily, ::Val{:alternative}) =
    FormulationTestFamily{:alternative}()
Agate.ModelFamilies.default_components(::FormulationTestFamily) =
    runtime_npz_definition().components
Agate.ModelFamilies.default_processes(::FormulationTestFamily{:default}) =
    runtime_npz_definition().processes
function Agate.ModelFamilies.default_processes(::FormulationTestFamily{:alternative})
    mortality = Agate.Processes.Mortality(
        Agate.Processes.LinearMortality();
        plankton=:P,
        bindings=(rate=:additional_mortality,),
        products=:D,
    )
    return merge(runtime_npz_definition().processes, (; mortality))
end
Agate.Parameters.parameter_definitions(::FormulationTestFamily{:default}) =
    runtime_npz_definition().parameters
function Agate.Parameters.parameter_definitions(::FormulationTestFamily{:alternative})
    return merge(
        runtime_npz_definition().parameters,
        (additional_mortality=Agate.Parameters.Parameter(2e-5),),
    )
end
Agate.ModelFamilies.setting_definitions(::FormulationTestFamily{:default}) =
    (carbon_ratio=Agate.ModelFamilies.ModelSetting(6.56; domain=:positive),)
Agate.ModelFamilies.setting_definitions(::FormulationTestFamily{:alternative}) =
    (carbon_ratio=Agate.ModelFamilies.ModelSetting(7.0; domain=:positive),)

# Existing family constructors need no recipe identifier for direct construction.
struct UnregisteredTestFamily <: Agate.ModelFamilies.AbstractModelFamily end
Agate.ModelFamilies.default_components(::UnregisteredTestFamily) =
    runtime_npz_definition().components
Agate.ModelFamilies.default_processes(::UnregisteredTestFamily) =
    runtime_npz_definition().processes
Agate.Parameters.parameter_definitions(::UnregisteredTestFamily) =
    runtime_npz_definition().parameters

struct InvalidFormulationFamily <: Agate.ModelFamilies.AbstractModelFamily end
Agate.Construction.family_id(::InvalidFormulationFamily) = :InvalidFormulation
Agate.ModelFamilies.select_formulation(::InvalidFormulationFamily, ::Val{:wrong_family}) =
    TestNPZFamily()
Agate.ModelFamilies.select_formulation(::InvalidFormulationFamily, ::Val{:not_a_family}) =
    nothing

@testset "Generic named formulations, settings, and AD" begin
    family = FormulationTestFamily()
    pfts = (P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],))
    default = construct(family; plankton_pfts=pfts)
    alternative = construct(family, :alternative; plankton_pfts=pfts)
    @test construct(family; formulation=:default, plankton_pfts=pfts).parameters ==
        default.parameters
    @test construct(UnregisteredTestFamily(); plankton_pfts=pfts).parameters ==
        default.parameters
    @test !hasproperty(default.parameters, :additional_mortality)
    @test alternative.parameters.additional_mortality == fill(2e-5, 2)
    @test model_settings(default).carbon_ratio == 6.56
    @test model_settings(alternative).carbon_ratio == 7.0

    args = runtime_npz_args()
    @test alternative(Val(:P_1), args...) < default(Val(:P_1), args...)
    @test construct(
        family; formulation=:alternative, plankton_pfts=pfts,
        setting_overrides=(carbon_ratio=8.0,),
        parameter_overrides=(additional_mortality=3e-5,),
    ).parameters.additional_mortality == fill(3e-5, 2)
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
        InvalidFormulationFamily(), :wrong_family; plankton_pfts=pfts
    )
    @test_throws r"must return an AbstractModelFamily" construct(
        InvalidFormulationFamily(), :not_a_family; plankton_pfts=pfts
    )

    # A named provider is selected at capture and replay, including model settings.
    original, recipe = construct_plus_recipe(family, :alternative; plankton_pfts=pfts)
    @test recipe.family == :FormulationTest
    @test recipe.formulation == :alternative
    @test original.parameters == alternative.parameters
    @test recipe == capture_model_recipe(
        family; formulation=:alternative, plankton_pfts=pfts
    )
    @test recipe != capture_model_recipe(family; plankton_pfts=pfts)
    encoded = encode_recipe(recipe)
    @test encoded["formulation"] == "alternative"
    @test encode_recipe(capture_model_recipe(family; plankton_pfts=pfts))["content_hash"] !=
        encoded["content_hash"]
    @test decode_recipe(encoded) == recipe
    replayed = construct(family, decode_recipe(encoded))
    @test replayed.parameters == alternative.parameters
    @test replayed(Val(:P_1), args...) == alternative(Val(:P_1), args...)
    @test construct_plus_manifest(family, recipe)[2].settings == (carbon_ratio=7.0,)
    configured, configured_recipe = construct_plus_recipe(
        family, :alternative; plankton_pfts=pfts,
        parameter_overrides=(additional_mortality=3e-5,),
        setting_overrides=(carbon_ratio=8.0,),
    )
    @test construct(family, configured_recipe).parameters == configured.parameters
    @test construct_plus_manifest(family, configured_recipe)[2].settings ==
        (carbon_ratio=8.0,)
    @test encode_recipe(construct_plus_recipe(
        family, :alternative; plankton_pfts=pfts, scalar_type=Float32
    )[2]) == encoded

    changed = deepcopy(encoded)
    changed["formulation"] = "default"
    @test_throws r"content_hash" decode_recipe(changed)
    changed = deepcopy(encoded)
    changed["formulation"] = "unavailable"
    changed["content_hash"] = Agate.Construction._recipe_hash(
        recipe.family, changed["realization"]; formulation=:unavailable
    )
    @test_throws r"unknown model formulation" construct(family, decode_recipe(changed))

    # Structure-aware size realization and construction-trait sensitivities use
    # the selected provider while preserving the existing numerical AD path.
    size_structure = (phytoplankton=(P=[2.0, 10.0],), zooplankton=(Z=[20.0, 100.0],))
    @test plankton_realization(family, size_structure; formulation=:alternative) ==
        recipe.plankton_pfts
    traits = active_traits(
        family, recipe; trait_selection=(specificity=(:Z_1,),)
    )
    @test traits.bgc.parameters == alternative.parameters
    @test length(traits.values) == 1
    @test traits.active_parameters.labels ==
        active_traits(family; formulation=:alternative, plankton_pfts=pfts,
            trait_selection=(specificity=(:Z_1,),)).active_parameters.labels

    for T in (Float32, Float64)
        bgc = construct(family, :alternative; plankton_pfts=pfts, scalar_type=T)
        @test model_settings(bgc).carbon_ratio isa T
        @test eltype(bgc.parameters.additional_mortality) == T
    end
    active = Agate.Runtime.active_parameters(alternative; maximum_growth_rate=(:P_1,))
    sensitivity(mu) = Agate.Runtime.parameterized(
        alternative, [mu]; active_parameters=active
    )(Val(:P_1), args...)
    derivative = ForwardDiff.derivative(sensitivity, 2e-5)
    @test isfinite(derivative) && !iszero(derivative)
end
