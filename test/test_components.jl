using Test
using Agate.Components:
    Plankton,
    Pool,
    element,
    states,
    reference_state,
    variable_states,
    state_element,
    size_structure,
    composition,
    realize_model_layout,
    component_entities,
    component_state_tracers,
    component_tracers,
    state_tracers,
    component_diameters
@testset "Component authoring" begin
    plankton = Plankton(;
        states=(nitrogen=:nitrogen,),
        reference_state=:nitrogen,
        size_structure=(n=3, min_esd=1.0, max_esd=100.0, spacing=:log),
    )
    pool = Pool(:carbon)

    @test states(plankton) == (:nitrogen,)
    @test reference_state(plankton) === :nitrogen
    @test isempty(variable_states(plankton))
    @test state_element(plankton, :nitrogen) === :nitrogen
    @test size_structure(plankton).n == 3
    @test element(pool) === :carbon

    layout = realize_model_layout((P=plankton, D=pool); scalar_type=Float32)
    @test component_tracers(layout, :P) == (:P_1, :P_2, :P_3)
    @test component_entities(layout, :D) == (:D,)
    @test component_tracers(layout, :D) == (:D,)
    @test collect(component_diameters(layout, :P)) ≈ Float32[1, 10, 100]
    @test isnothing(component_diameters(layout, :D))

    singleton_layout = realize_model_layout((
        B=Plankton(;
            states=(carbon=:carbon,), reference_state=:carbon, size_structure=[4.0]
        ),
    ))
    @test component_tracers(singleton_layout, :B) == (:B_1,)
    @test component_diameters(singleton_layout, :B) == (4.0,)

    @test_throws ArgumentError Plankton(; states=nothing, reference_state=:carbon)
    mixed = Plankton(;
        states=(carbon=:carbon, nitrogen=:nitrogen),
        reference_state=:carbon,
        composition=(phosphorus=:phosphorus_to_carbon,),
    )
    @test composition(mixed) == (phosphorus=:phosphorus_to_carbon,)
    @test_throws ArgumentError Plankton(;
        states=(carbon=:carbon,),
        reference_state=:carbon,
        composition=(carbon=:carbon_ratio,),
    )
    @test_throws ArgumentError Plankton(;
        states=(carbon=:carbon,), reference_state=:carbon, composition=(nitrogen=0.2,)
    )
    @test_throws MethodError Pool(nothing)
    @test_throws ArgumentError realize_model_layout((P=plankton, P_1=Pool(:nitrogen)))
end

@testset "Populations without prescribed diameters" begin
    biomass = (states=(biomass=:carbon,), reference_state=:biomass)
    for count in (true, false, 0, -1, 2.0)
        @test_throws ArgumentError Plankton(; biomass..., count)
    end
    @test_throws ArgumentError Plankton(; biomass..., count=1, size_structure=[2.0])

    single = Plankton(; biomass..., count=Int32(1))
    @test component_entities(realize_model_layout((P=single,)), :P) == (:P_1,)
    defaults = (P=(small=[4.0, 2.0],),)
    sized = realize_model_layout((P=single,); plankton_defaults=defaults)
    @test component_diameters(sized, :P) == (2.0, 4.0)
    removed = realize_model_layout((P=single,); plankton_pfts=(P=0,))
    @test isempty(component_entities(removed, :P))

    for states in (biomass.states, (biomass=:carbon, chlorophyll=nothing))
        plankton = Plankton(; states, reference_state=:biomass, count=2)
        layout = realize_model_layout((P=plankton,))
        @test component_entities(layout, :P) == (:P_1, :P_2)
        @test component_diameters(layout, :P) == (nothing, nothing)
        @test length(component_tracers(layout, :P)) == 2 * length(states)
    end
end

@testset "Multi-state plankton identity and realization" begin
    plankton = Plankton(;
        states=(biomass=:carbon, reserve_n=:nitrogen, reserve_p=:phosphorus),
        reference_state=:biomass,
        size_structure=[2.0, 10.0],
    )
    @test states(plankton) == (:biomass, :reserve_n, :reserve_p)
    @test reference_state(plankton) === :biomass
    @test variable_states(plankton) == (:reserve_n, :reserve_p)
    @test state_element(plankton, :reserve_n) === :nitrogen
    @test_throws ArgumentError state_element(plankton, :iron)

    layout = realize_model_layout((P=plankton, DIN=Pool(:nitrogen)); scalar_type=Float32)
    @test component_entities(layout, :P) == (:P_1, :P_2)
    @test component_tracers(layout, :P) == (
        :P_1_biomass,
        :P_1_reserve_n,
        :P_1_reserve_p,
        :P_2_biomass,
        :P_2_reserve_n,
        :P_2_reserve_p,
    )
    @test component_state_tracers(layout, :P) == (
        biomass=(:P_1_biomass, :P_2_biomass),
        reserve_n=(:P_1_reserve_n, :P_2_reserve_n),
        reserve_p=(:P_1_reserve_p, :P_2_reserve_p),
    )
    @test state_tracers(layout, :P, :reserve_n) == (:P_1_reserve_n, :P_2_reserve_n)
    @test component_diameters(layout, :P) == (2.0f0, 10.0f0)
    explicit_pft_layout = realize_model_layout(
        (P=plankton, DIN=Pool(:nitrogen));
        scalar_type=Float32,
        plankton_pfts=(P=(P=[2.0, 10.0],),),
    )
    @test component_entities(explicit_pft_layout, :P) == component_entities(layout, :P)
    @test component_tracers(explicit_pft_layout, :P) == component_tracers(layout, :P)
    @test component_state_tracers(explicit_pft_layout, :P) ==
        component_state_tracers(layout, :P)
    @test component_diameters(explicit_pft_layout, :P) == component_diameters(layout, :P)

    @test_throws ArgumentError Plankton(; states=(carbon=:carbon,), reference_state=nothing)
    @test_throws ArgumentError Plankton(; states=NamedTuple(), reference_state=:carbon)
    @test_throws ArgumentError Plankton(; states=(biomass=1,), reference_state=:biomass)
    @test_throws ArgumentError Plankton(; states=(a=:carbon, b=:carbon), reference_state=:a)
    @test_throws ArgumentError Plankton(;
        states=(nitrogen=:nitrogen,), reference_state=:carbon
    )

    photoacclimating = Plankton(;
        states=(carbon=:carbon, nitrogen=:nitrogen, chlorophyll=nothing),
        reference_state=:carbon,
    )
    @test variable_states(photoacclimating) == (:nitrogen, :chlorophyll)
    @test Tuple(
        state_element(photoacclimating, state) for state in states(photoacclimating)
    ) == (:carbon, :nitrogen, nothing)

    abundance = Plankton(; states=(abundance=nothing,), reference_state=:abundance)
    @test isnothing(state_element(abundance, reference_state(abundance)))
end
