using Agate
using Agate.Processes: Growth, Grazing
using Agate.Introspection:
    tracer_names,
    tracer_indices,
    runtime_parameter_names,
    parameter_domains,
    pfts,
    plankton_tracers,
    plankton_diameters,
    nonplankton_tracers,
    tracer_groups,
    interaction_matrix,
    realized_rate_records,
    model_summary
using Test

@testset "Public introspection helpers" begin
    @testset "Model-constructed instance" begin
        bgc = npzd_model(; grid=dummy_grid(Float32))

        @test tracer_names(bgc) == [:N, :D, :P_1, :P_2, :Z_1, :Z_2]
        @test tracer_indices(bgc) == (N=1, D=2, P_1=3, P_2=4, Z_1=5, Z_2=6)

        groups = tracer_groups(bgc)
        @test groups.all == tracer_names(bgc)
        @test groups.entities_by_pft.Z == [:Z_1, :Z_2]
        @test groups.entities_by_pft.P == [:P_1, :P_2]
        @test groups.plankton == [:P_1, :P_2, :Z_1, :Z_2]
        @test groups.nonplankton == [:N, :D]
        @test pfts(bgc) == groups.entities_by_pft
        @test plankton_tracers(bgc) == groups.plankton
        @test length(plankton_diameters(bgc)) == length(groups.plankton)
        @test eltype(plankton_diameters(bgc)) === Float32
        @test nonplankton_tracers(bgc) == groups.nonplankton
        @test !model_summary(bgc).has_sinking_velocities
        sinking_bgc = npzd_model(; sinking_tracers=(D=1.0,))
        @test model_summary(sinking_bgc).has_sinking_velocities

        pars = runtime_parameter_names(bgc)
        @test pars ==
            model_summary(bgc).runtime_parameter_names ==
            collect(keys(bgc.parameters))
        @test :data ∉ pars
        @test :palatability_matrix in pars
        @test :assimilation_matrix in pars
        @test :interactions ∉ pars
        @test parameter_domains(bgc, :assimilation_matrix) == (:unit_interval,)

        pal = interaction_matrix(bgc, :palatability_matrix)
        assim = interaction_matrix(bgc, :assimilation_matrix)

        @test pal.parameter == :palatability_matrix
        @test assim.parameter == :assimilation_matrix
        @test pal.rows == [:Z_1, :Z_2]
        @test pal.columns == [:P_1, :P_2]
        @test assim.rows == pal.rows
        @test assim.columns == pal.columns
        @test pal.row_axis == :consumer
        @test pal.column_axis == :resource
        @test size(pal.matrix) == (length(pal.rows), length(pal.columns))
        @test size(assim.matrix) == (length(assim.rows), length(assim.columns))

        @test_throws ArgumentError interaction_matrix(bgc, :consumer_global)
        message = argument_error_message(() -> interaction_matrix(bgc, :unknown))
        @test occursin("palatability", message)
        @test occursin("assimilation", message)

        phyto_diameters = [2.0, sqrt(20.0), 10.0]
        zoo_diameters = [20.0, 100.0]
        weights = Float64[0.1 0.2 0.3; 0.4 0.5 0.6]
        sized_bgc = npzd_model(;
            plankton_pfts=(; P=(P=phyto_diameters,), Z=(Z=zoo_diameters,)),
            parameters=(palatability_matrix=copy(weights),),
        )
        interactions = interaction_matrix(sized_bgc, :palatability_matrix)
        @test interactions.rows == [:Z_1, :Z_2]
        @test interactions.columns == [:P_1, :P_2, :P_3]
        @test interactions.matrix == weights
        @test plankton_tracers(sized_bgc) == [:P_1, :P_2, :P_3, :Z_1, :Z_2]
        @test plankton_diameters(sized_bgc) ≈ [phyto_diameters; zoo_diameters]

        named_bgc = npzd_model(; plankton_pfts=npzd_named_pfts(), grid=dummy_grid(Float32))

        @test keys(tracer_indices(named_bgc)) == Tuple(tracer_names(named_bgc))
        named_pfts = pfts(named_bgc)
        @test keys(named_pfts) == (:diat, :dino, :mesozoo, :microzoo)
        @test named_pfts.microzoo == [:microzoo_1, :microzoo_2]
        @test named_pfts.mesozoo == [:mesozoo_1]
        @test named_pfts.diat == [:diat_1, :diat_2, :diat_3]
        @test named_pfts.dino == [:dino_1, :dino_2]
        state = fill(0.1f0, length(tracer_names(named_bgc)))
        for (group, classes) in (
            (:diat, Tuple(named_pfts.diat)), (:P, Tuple([named_pfts.diat; named_pfts.dino]))
        )
            @test diagnostic_at(
                named_bgc, state, Growth; tracer=group, auxiliary=(PAR=100.0f0,)
            ) == diagnostic_at(
                named_bgc, state, Growth; tracer=classes, auxiliary=(PAR=100.0f0,)
            )
        end
        @test plankton_diameters(named_bgc) ≈ [2.0, 5.0, 10.0, 8.0, 20.0, 100.0, 30.0, 60.0]

        named_pal = interaction_matrix(named_bgc, :palatability_matrix)
        @test named_pal.rows == [:mesozoo_1, :microzoo_1, :microzoo_2]
        @test named_pal.columns == [:diat_1, :diat_2, :diat_3, :dino_1, :dino_2]
    end

    @testset "Authored model without plankton PFTs" begin
        components = (X=Agate.Components.Pool(:carbon), Y=Agate.Components.Pool(:carbon))
        processes = (
            transfer=Agate.Processes.Remineralization(
                Agate.Processes.LinearRemineralization();
                sources=:X,
                destination=:Y,
                bindings=(rate=(X=:rate,),),
            ),
        )
        parameter_definitions = (
            rate=Agate.Parameters.Parameter(Agate.Parameters.ConstantDefault(1.0)),
        )
        model = Agate.Construction.construct(
            Agate.Processes.ModelDefinition(; components, processes, parameter_definitions)
        )
        groups = tracer_groups(model)

        @test tracer_names(model) == [:X, :Y]
        @test tracer_indices(model) == (X=1, Y=2)
        @test (groups.all, groups.plankton, groups.nonplankton, groups.entities_by_pft) ==
            ([:X, :Y], Symbol[], [:X, :Y], NamedTuple())
        @test pfts(model) == NamedTuple()
        @test isempty(plankton_diameters(model))
        @test runtime_parameter_names(model) == [:rate]
        @test_throws ArgumentError interaction_matrix(model, :palatability_matrix)
    end
end

@testset "Realized rate introspection" begin
    bgc = npzd_model()
    state, auxiliary = npzd_state(), (PAR=100.0,)
    args = model_inputs(bgc, state; auxiliary)
    rows = realized_rate_records(bgc, Grazing)
    @test length(rows) == 4
    @test rows == realized_rate_records(bgc, :grazing_Z_on_P)
    @test isempty(realized_rate_records(bgc, :unknown))
    @test_throws ArgumentError realized_rate_records((; parameters=(;)))
    @test all(
        abs(sum(route.term(bgc, args) for route in row.routes)) < 1e-18 for row in rows
    )
    losses = diagnostic_at(bgc, state, Agate.Diagnostics.GrazingLoss; auxiliary)
    gains = diagnostic_at(bgc, state, Agate.Diagnostics.GrazingGain; auxiliary)
    for resource in (:P_1, :P_2)
        ingestion = sum(
            row.rate(bgc, args) for row in rows if row.participants.resource === resource
        )
        @test ingestion ≈ losses[Symbol("GrazingLoss_", resource)]
    end
    for consumer in (:Z_1, :Z_2)
        assimilation = sum(
            route.term(bgc, args) for row in rows for
            route in row.routes if row.participants.consumer === consumer &&
                route.target === consumer &&
                route.sign > 0
        )
        @test assimilation ≈ gains[Symbol("GrazingGain_", consumer)]
    end
end
