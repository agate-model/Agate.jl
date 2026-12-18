using Agate
using Test

using Agate.Components:
    Plankton,
    realize_model_layout,
    component_entities,
    component_diameters,
    component_tracers

@testset "Size-structure input normalization" begin
    plankton = Plankton(; states=(carbon=:carbon,), reference_state=:carbon)
    components = (Z=plankton, P=plankton)
    single = (P=plankton,)
    layout = realize_model_layout(
        components;
        plankton_pfts=(
            Z=(Z=(n=2, min_esd=20.0, max_esd=100.0, spacing=:linear),),
            P=(P=(n=3, min_esd=2.0, max_esd=10.0, spacing=:log),),
        ),
    )

    @test component_entities(layout, :Z) == (:Z_1, :Z_2)
    @test component_entities(layout, :P) == (:P_1, :P_2, :P_3)
    @test component_diameters(layout, :Z) == (20.0, 100.0)
    @test collect(component_diameters(layout, :P)) ≈ [2.0, sqrt(20.0), 10.0]

    singleton = realize_model_layout(single; plankton_pfts=(P=(small=[2.0], large=[5.0]),))
    @test component_entities(singleton, :P) == (:large_1, :small_1)
    @test component_diameters(singleton, :P) == (5.0, 2.0)
    reordered = realize_model_layout(single; plankton_pfts=(P=(large=[5.0], small=[2.0]),))
    @test component_entities(reordered, :P) == component_entities(singleton, :P)

    # An omitted group contributes neither entities nor tracers.
    optional = realize_model_layout(
        components; plankton_pfts=(Z=0, P=(small=[2.0], large=0))
    )
    @test component_entities(optional, :Z) == ()
    @test component_diameters(optional, :Z) == ()
    @test component_entities(optional, :P) == (:small_1,)
    @test component_tracers(optional, :P) == (:small_1,)
    @test isempty(component_tracers(optional, :Z))
    @test component_entities(
        realize_model_layout(components; plankton_pfts=(Z=0, P=(small=[4.0],))), :P
    ) == (:small_1,)
    omitted = Plankton(;
        states=(carbon=:carbon,), reference_state=:carbon, size_structure=0
    )
    @test isempty(component_tracers(realize_model_layout((P=omitted,)), :P))
    empty_layout = realize_model_layout(components; plankton_pfts=(Z=0, P=0))
    @test all(group -> isempty(component_tracers(empty_layout, group)), keys(components))

    unspecified_message = argument_error_message(() -> realize_model_layout(single))
    @test occursin("unspecified size structure", unspecified_message)
    @test occursin("plankton_pfts", unspecified_message)

    bad_path = "plankton PFT :P size_structure"
    for invalid in (
        Float64[],
        [1.0, 0.0],
        [1.0, Inf],
        [true],
        nothing,
        1,
        2,
        -1,
        (n=0, min_esd=1.0, max_esd=2.0, spacing=:log),
        (n=true, min_esd=1.0, max_esd=2.0, spacing=:log),
        (n=2, min_esd=0.0, max_esd=2.0, spacing=:log),
        (n=2, min_esd=2.0, max_esd=1.0, spacing=:log),
        (n=2, min_esd=1.0, max_esd=2.0, spacing=:unsupported),
        (n=1, min_esd=1.0, max_esd=2.0, spacing=:log),
        (n=1, min_esd=5.0, max_esd=5.0, spacing=:log),
        (n=2, min_esd=1.0, max_esd=2.0, spacing=:log, extra=true),
    )
        message = argument_error_message(
            () -> realize_model_layout(single; plankton_pfts=(P=(P=invalid,),))
        )
        @test occursin(bad_path, message)
        invalid === nothing && @test occursin("unspecified", message)
    end

    @test_throws ArgumentError realize_model_layout(
        (
            P=Plankton(;
                states=(carbon=:carbon,), reference_state=:carbon, size_structure=[1e-80]
            ),
        );
        scalar_type=Float32,
    )
end
