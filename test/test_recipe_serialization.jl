using Agate.Construction:
    ModelRecipe,
    construct,
    construct_plus_recipe,
    construct_plus_manifest,
    capture_model_recipe,
    encode_recipe,
    decode_recipe,
    export_recipe,
    import_recipe
using Agate.Library.Allometry: Allometry, AllometricParam, SplitPowerLaw
using OceanBioME: BoxModelGrid
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Units: day
using Test

struct AlternativeTestNPZFamily <: Agate.ModelFamilies.AbstractModelFamily end
Agate.Construction.family_id(::AlternativeTestNPZFamily) = :TestNPZ
function Agate.ModelFamilies.component_definitions(::AlternativeTestNPZFamily)
    return npzd_definition().components
end
function Agate.ModelFamilies.process_definitions(::AlternativeTestNPZFamily)
    return npzd_definition().processes
end
function Agate.Parameters.parameter_definitions(::AlternativeTestNPZFamily)
    return merge(
        npzd_definition().parameter_definitions,
        (detritus_remineralization=Agate.Parameters.Parameter(2e-5),),
    )
end
function Agate.ModelFamilies.select_variant(::TestNPZFamily, ::Val{:alternative})
    return AlternativeTestNPZFamily()
end

Allometry.allometric_relationship_identifier(::typeof(mortality_share)) = :mortality_share
Allometry.allometric_relationship_from_identifier(::Val{:mortality_share}) = mortality_share

function test_recipe_replay(family, model, recipe, document=encode_recipe(recipe))
    decoded = decode_recipe(document)
    @test decoded == recipe
    @test encode_recipe(decoded) == document
    replayed = construct(family, decoded)
    @test replayed.parameters == model.parameters
    return replayed
end

@testset "Indexed mortality fractions survive recipe replay" begin
    family = TestMortalityFamily()
    function replay(share; kwargs...)
        model, recipe = construct_plus_recipe(
            family; parameter_overrides=(; share), kwargs...
        )
        bgc = test_recipe_replay(family, model, recipe)
        test_tendencies(bgc, mortality_state(), (PON=2.5, DON=1.5, P_1=-1.0, P_2=-3.0))
        return bgc
    end
    shares = (P_2=0.75, P_1=0.25)
    replay(shares)
    counted = replay(shares; plankton_pfts=(P=(P=(count=2,),),))
    @test Agate.Introspection.plankton_diameters(counted) == [nothing, nothing]
    bgc = replay(mortality_law())

    # Changing the coefficient after replay must still change both fractions.
    active = Agate.Runtime.active_parameters(bgc; share=(; half_saturation=true))
    p = Agate.Runtime.realize_parameters(active, [1.0])
    updated = Agate.Runtime.parameterized(bgc, p; active_parameters=active)
    test_tendencies(updated, mortality_state(), (PON=3.2, DON=0.8))
    @test diagnostic_at(updated, mortality_state(), Agate.Diagnostics.MortalityLoss) ==
        (MortalityLoss_P_1=1.0, MortalityLoss_P_2=3.0)
end

@testset "Mixed population counts and diameters" begin
    family = TestMortalityFamily()
    inputs = (;
        plankton_pfts=(P=(Q=[4.0], P=(count=2,)),),
        parameter_overrides=(rate=0.5,),
        sinking_tracers=(P_2=0.1,),
    )
    recipe = capture_model_recipe(family; inputs...)
    doc = encode_recipe(recipe)
    @test doc["schema"] == Agate.Construction.recipe_schema() == "agate.model_recipe.v0.5"
    spec = doc["realization"]["plankton_pfts"]["P"]["P"]
    @test spec == Dict("kind" => "count", "n" => 2)
    grid = BoxModelGrid(Float64)
    _, manifest = construct_plus_manifest(family, decode_recipe(doc); grid)
    @test manifest == last(construct_plus_manifest(family, recipe; grid))
    @test manifest.plankton_diameters == (nothing, nothing, 4.0)
    @test manifest.sinking_tracers == inputs.sinking_tracers
    @test_throws r"population counts" decode_recipe(
        merge(doc, Dict("schema" => "agate.model_recipe.v0.4"))
    )
    for invalid in (0, true, 1.5)
        spec["n"] = invalid
        @test_throws r"positive integer" decode_recipe(doc)
    end
end

@testset "Generic model-family recipe serialization and replay" begin
    family = TestNPZFamily()
    pfts = (P=(P=[2.0, 10.0],), Z=(Z=[20.0, 100.0],))
    grid = BoxModelGrid(Float32)
    bgc, default_recipe = construct_plus_recipe(family; plankton_pfts=pfts, grid)
    replayed = construct(family, default_recipe; grid)
    direct = construct(npzd_definition(); plankton_pfts=pfts, grid)
    @test bgc.parameters == replayed.parameters == direct.parameters
    @test required_biogeochemical_tracers(bgc) == required_biogeochemical_tracers(replayed)

    # The family and recipe routes share one construction path. Selecting two
    # traits of the same output collects its four entries just once.
    selection = (specificity=(:Z_2, :Z_1), optimum_predator_prey_ratio=(:Z_1,))
    derived = Agate.Runtime.active_parameters(replayed; selection...)
    configured = Agate.Runtime.active_parameters(bgc; selection...)
    @test derived.labels ==
        ("specificity.Z_2", "specificity.Z_1", "optimum_predator_prey_ratio.Z_1")
    @test derived.runtime_parameters.labels == configured.runtime_parameters.labels
    @test length(derived.runtime_parameters) == 4
    input_values = Float32[0.6, 0.4, 8.0]
    expected = construct(
        family;
        plankton_pfts=pfts,
        grid,
        parameter_overrides=(
            specificity=(Z_2=0.6, Z_1=0.4), optimum_predator_prey_ratio=(Z_1=8.0,)
        ),
    )
    p = Agate.Runtime.realize_parameters(derived, input_values)
    @test p == Agate.Runtime.realize_parameters(configured, input_values)
    @test p == Agate.Runtime.active_parameters(
        expected;
        palatability_matrix=((:Z_1, :P_1), (:Z_1, :P_2), (:Z_2, :P_1), (:Z_2, :P_2)),
    ).values

    # Provider selection supplies scientific defaults; the recipe supplies configuration.
    other = construct(AlternativeTestNPZFamily(), default_recipe; grid)
    @test other.parameters.detritus_remineralization == Float32(2e-5)
    @test other.parameters.detritus_remineralization !=
        bgc.parameters.detritus_remineralization

    pfts = (P=(diat=[2.0, 8.0],), Z=(microzoo=[30.0, 90.0],))
    inputs = (;
        plankton_pfts=pfts,
        parameter_overrides=(;
            maximum_growth_rate=(diat_2=1.25e-5,),
            palatability_matrix=Float32[0.8 0.2; 0.3 0.7],
        ),
        sinking_tracers=(D=2.5 / day,),
        open_bottom=false,
    )
    original, recipe = construct_plus_recipe(family; inputs..., grid)
    encoded = encode_recipe(recipe)
    decoded = decode_recipe(encoded)
    @test recipe.family == :TestNPZ
    @test decoded == recipe
    @test encoded["schema"] ==
        Agate.Construction.recipe_schema(recipe) ==
        "agate.model_recipe.v0.4"
    @test encoded["family"] == "TestNPZ"
    @test encoded["formulation"] == "default"
    @test Set(keys(encoded)) ==
        Set(("schema", "family", "formulation", "realization", "content_hash"))
    @test Set(keys(encoded["realization"])) == Set((
        "plankton_pfts",
        "parameter_overrides",
        "setting_overrides",
        "sinking_tracers",
        "open_bottom",
    ))
    @test startswith(encoded["content_hash"], "sha256:")
    @test length(encoded["content_hash"]) == 71
    @test keys(recipe.plankton_pfts) == (:P, :Z)
    @test recipe.parameter_overrides == inputs.parameter_overrides
    @test recipe.sinking_tracers == inputs.sinking_tracers
    @test !recipe.open_bottom

    reconstructed, manifest = construct_plus_manifest(family, decoded; grid)
    @test reconstructed.parameters == original.parameters
    state = (
        N=7.0f0, D=1.0f0, diat_1=0.02f0, diat_2=0.04f0, microzoo_1=0.03f0, microzoo_2=0.05f0
    )
    auxiliary = (PAR=100.0f0,)
    test_tendencies(
        reconstructed, state, model_tendencies(original, state; auxiliary); auxiliary
    )
    @test manifest.parameter_values.maximum_growth_rate ==
        original.parameters.maximum_growth_rate
    @test manifest.tracer_order == required_biogeochemical_tracers(original)
    @test manifest.pft_entities ==
        (diat=(:diat_1, :diat_2), microzoo=(:microzoo_1, :microzoo_2))
    @test manifest.scalar_type == Float32
    @test manifest.sinking_tracers.D isa Float32

    mktemp() do path, io
        close(io)
        @test export_recipe(path, recipe) == path
        @test import_recipe(path) == recipe
        @test construct(family, import_recipe(path); grid).parameters == original.parameters
    end

    # Empty communities round-trip through the existing recipe and replay API.
    for pfts in ((P=(small=[2.0],), Z=0), (P=0, Z=0))
        model, empty_recipe = construct_plus_recipe(family; plankton_pfts=pfts)
        document = encode_recipe(empty_recipe)
        @test isempty(document["realization"]["plankton_pfts"]["Z"])
        @test length(document["realization"]["plankton_pfts"]["P"]) ==
            length(empty_recipe.plankton_pfts.P)
        test_recipe_replay(family, model, empty_recipe, document)
    end

    # Canonical order and content fingerprint describe configuration, not runtime precision.
    pfts_a = (P=(small=[2.0, 1.0], large=[3.0]), Z=(Z=[10.0],))
    pfts_b = (Z=(Z=[10.0],), P=(large=[3.0], small=[1.0, 2.0]))
    override_a = (maximum_growth_rate=(small_2=2e-5, large_1=1e-5),)
    override_b = (maximum_growth_rate=(large_1=1e-5, small_2=2e-5),)
    recipe_a = capture_model_recipe(
        family;
        plankton_pfts=pfts_a,
        parameter_overrides=override_a,
        sinking_tracers=(D=2.0,),
    )
    recipe_b = capture_model_recipe(
        family;
        plankton_pfts=pfts_b,
        parameter_overrides=override_b,
        sinking_tracers=(D=2.0,),
    )
    @test recipe_a == recipe_b && isequal(recipe_a, recipe_b)
    @test Dict(recipe_a => :same)[recipe_b] == :same
    @test encode_recipe(recipe_a)["content_hash"] == encode_recipe(recipe_b)["content_hash"]
    @test encode_recipe(decode_recipe(encode_recipe(recipe_a))) == encode_recipe(recipe_a)

    allometric = capture_model_recipe(
        family;
        plankton_pfts=pfts,
        parameter_overrides=(
            maximum_growth_rate=AllometricParam(
                SplitPowerLaw();
                prefactor=1.2e-5,
                breakpoint=3.0,
                small_exponent=0.28,
                large_exponent=-0.15,
            ),
        ),
    )
    @test decode_recipe(encode_recipe(allometric)) == allometric

    _, float32_recipe = construct_plus_recipe(
        family; plankton_pfts=pfts, grid=BoxModelGrid(Float32)
    )
    _, float64_recipe = construct_plus_recipe(
        family; plankton_pfts=pfts, grid=BoxModelGrid(Float64)
    )
    @test encode_recipe(float32_recipe) == encode_recipe(float64_recipe)
    # The same precision-independent recipe identity applies to named variants.
    alternative_recipe32 = construct_plus_recipe(
        family, :alternative; plankton_pfts=pfts, grid
    )[2]
    @test encode_recipe(alternative_recipe32) == encode_recipe(
        capture_model_recipe(family; variant=:alternative, plankton_pfts=pfts)
    )
    _, manifest64 = construct_plus_manifest(
        family, float32_recipe; grid=BoxModelGrid(Float64)
    )
    @test manifest64.scalar_type == Float64

    # Decode is independent of any global family registry; the chosen provider checks identity.
    other_recipe = ModelRecipe(:OtherModel, recipe.plankton_pfts, (;), (;), nothing, true)
    wrong_family = decode_recipe(encode_recipe(other_recipe))
    @test wrong_family.family == :OtherModel
    @test_throws r"Recipe family" construct(family, wrong_family)
    @test_throws ArgumentError decode_recipe("not a recipe document")
    tampered = deepcopy(encoded)
    tampered["realization"]["open_bottom"] = true
    @test_throws r"content_hash" decode_recipe(tampered)
    @test_throws r"Unsupported Agate recipe schema" decode_recipe(
        merge(encoded, Dict("schema" => "agate.model_recipe.v0.2"))
    )
    invalid_diameter = deepcopy(recipe)
    invalid_diameter.plankton_pfts.P.diat.diameters[1] = 0.0
    @test_throws r"diat.*positive" decode_recipe(encode_recipe(invalid_diameter))

    # Invalid content fails atomically, leaving the existing recipe file unchanged.
    mktemp() do path, io
        write(io, "original")
        close(io)
        invalid = ModelRecipe(
            recipe.family,
            recipe.plankton_pfts,
            (unsupported=Dict(:key => 1),),
            recipe.setting_overrides,
            recipe.sinking_tracers,
            recipe.open_bottom,
        )
        @test_throws ArgumentError export_recipe(path, invalid)
        @test read(path, String) == "original"
    end
end

@testset "Recipe replay with empty parameter arrays" begin
    family = TestNPZFamily()
    for (pfts, width) in (((Z=0,), 2), ((P=0, Z=0), 0))
        overrides = (maximum_predation_rate=Float64[], palatability_matrix=zeros(0, width))
        model, recipe = construct_plus_recipe(
            family; plankton_pfts=pfts, parameter_overrides=overrides
        )
        mktemp() do path, io
            close(io)
            export_recipe(path, recipe)
            imported = import_recipe(path)
            @test imported.parameter_overrides == overrides
            @test construct(family, imported).parameters == model.parameters
        end
    end

    # With no pairs, allometric palatability needs no diameters on either axis.
    for (pfts, shape) in
        (((Z=0, P=(P=(count=2,),)), (0, 2)), ((P=0, Z=(Z=(count=2,),)), (2, 0)))
        model, recipe = construct_plus_recipe(family; plankton_pfts=pfts)
        replay = test_recipe_replay(family, model, recipe)
        @test size(replay.parameters.palatability_matrix) == shape
    end

    # Hold the community fixed so only the array shape distinguishes these recipes.
    recipes = map((Float64[], zeros(0, 0), zeros(0, 2))) do value
        capture_model_recipe(family; parameter_overrides=(palatability_matrix=value,))
    end
    @test allunique(recipes)
    @test allunique(map(recipe -> encode_recipe(recipe)["content_hash"], recipes))
end

@testset "Legacy sized recipes and their variants" begin
    # Keep both the document and its digest independent of the current encoder.
    small = Dict("kind" => "list", "diameters" => [2.0])
    previous = Dict(
        "schema" => "agate.model_recipe.v0.3",
        "family" => "TestNPZ",
        "realization" => Dict(
            "plankton_pfts" => Dict("P" => Dict("small" => small), "Z" => Dict()),
            "parameter_overrides" => Dict("maximum_growth_rate" => 0.5),
            "setting_overrides" => Dict(),
            "sinking_tracers" => Dict("D" => 2.0),
            "open_bottom" => false,
        ),
        "content_hash" => "sha256:61933bc8fd6c5bf89d028a8f845ec8d2270618151167041a9b1ecf35141cc150",
    )
    @test decode_recipe(previous) == capture_model_recipe(
        TestNPZFamily();
        plankton_pfts=(P=(small=[2.0],), Z=0),
        parameter_overrides=(maximum_growth_rate=0.5,),
        sinking_tracers=(D=2.0,),
        open_bottom=false,
    )
    named = merge(
        previous,
        Dict(
            "schema" => "agate.model_recipe.v0.4",
            "formulation" => "alternative",
            "content_hash" => "sha256:0fad886e590110d6f2634ec461d0a047b337787a607eb0e1facade327a4e6818",
        ),
    )
    @test encode_recipe(decode_recipe(named)) == named
    @test_throws r"unsupported field.*formulation" decode_recipe(
        merge(previous, Dict("formulation" => "default"))
    )
    @test_throws r"missing required field.*formulation" decode_recipe(
        delete!(named, "formulation")
    )
end
