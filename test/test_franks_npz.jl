using Agate.Components: Plankton, Pool
using Agate.Construction: construct
using Agate.Parameters: Parameter
using Agate.Processes:
    ModelDefinition,
    Growth,
    Light,
    NutrientResponse,
    Monod,
    Smith,
    Consumption,
    IvlevGrazing,
    Mortality,
    LinearMortality
using ForwardDiff
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers

include("reference/franks_npz.jl")

function franks_npz_definition(p=FRANKS_NPZ_PARAMETERS)
    nitrogen_plankton(size) = Plankton(;
        states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[size]
    )
    components = (N=Pool(:nitrogen), P=nitrogen_plankton(1.0), Z=nitrogen_plankton(10.0))
    processes = (
        growth=Growth(;
            plankton=:P,
            reference_resource=:N,
            bindings=(maximum_rate=:maximum_growth_rate,),
            factors=(
                light=Light(Smith(); driver=:PAR, bindings=(alpha=:light_slope,)),
                nutrients=NutrientResponse(
                    Monod();
                    resource=:N,
                    bindings=(half_saturation=:nutrient_half_saturation,),
                ),
            ),
        ),
        grazing=Consumption(
            IvlevGrazing();
            consumers=:Z,
            resources=:P,
            bindings=(
                maximum_rate=:maximum_grazing_rate,
                ivlev_coefficient=:ivlev_coefficient,
                palatability=:palatability,
                assimilation=:assimilation,
            ),
            unassimilated_products=:N,
        ),
        mortality_P=Mortality(
            LinearMortality();
            plankton=:P,
            products=:N,
            bindings=(rate=:phytoplankton_mortality,),
        ),
        mortality_Z=Mortality(
            LinearMortality();
            plankton=:Z,
            products=:N,
            bindings=(rate=:zooplankton_mortality,),
        ),
    )
    parameter_definitions = (
        maximum_growth_rate=Parameter([p.maximum_growth_rate]),
        light_slope=Parameter([p.light_slope]),
        nutrient_half_saturation=Parameter([p.nutrient_half_saturation]),
        maximum_grazing_rate=Parameter([p.maximum_grazing_rate]),
        ivlev_coefficient=Parameter([p.ivlev_coefficient]),
        palatability=Parameter(reshape([1.0], 1, 1)),
        assimilation=Parameter(reshape([p.assimilation], 1, 1)),
        phytoplankton_mortality=Parameter([p.phytoplankton_mortality]),
        zooplankton_mortality=Parameter([p.zooplankton_mortality]),
    )
    return ModelDefinition(; components, processes, parameter_definitions)
end

@testset "Franks-style NPZ independent tendencies and diagnostics" begin
    reference = FranksNPZ(FRANKS_NPZ_PARAMETERS)
    model = construct(franks_npz_definition())
    @test required_biogeochemical_tracers(model) == (:N, :P_1, :Z_1)

    for (N, P, Z, PAR) in (
        (2.0, 1.5, 0.4, 120.0),
        (0.0, 2.0, 0.6, 50.0),
        (2.0, 0.0, 0.6, 50.0),
        (2.0, 1.0, 0.0, 50.0),
        (2.0, 1.0, 0.6, 0.0),
        (0.0, 0.0, 0.0, 0.0),
    )
        args = (0.0, 0.0, 0.0, 0.0, N, P, Z, PAR)
        actual = model_tendencies(model, args)
        expected = (
            N=reference(Val(:N), args...),
            P_1=reference(Val(:P), args...),
            Z_1=reference(Val(:Z), args...),
        )
        @test all(
            isapprox(
                getproperty(actual, tracer),
                getproperty(expected, tracer);
                rtol=1e-12,
                atol=1e-14,
            ) for tracer in keys(expected)
        )
        @test isapprox(sum(values(actual)), 0.0; atol=1e-14)
    end
    state = (N=1.0, P_1=0.0, Z_1=0.6)
    specific = diagnostic_at(
        model,
        state,
        Agate.Diagnostics.GrazingLoss;
        tracer=:P_1,
        specific=true,
        auxiliary=(PAR=100.0,),
    )
    @test only(values(specific)) ≈
        FRANKS_NPZ_PARAMETERS.maximum_grazing_rate *
          0.6 *
          FRANKS_NPZ_PARAMETERS.ivlev_coefficient
end

@testset "Ivlev grazing saturation, zero-prey limit, and AD" begin
    p = FRANKS_NPZ_PARAMETERS
    gmax, lambda = p.maximum_grazing_rate, p.ivlev_coefficient
    response = Agate.Library.Predation.ivlev_predation_loss
    P1, P2, Z = 1.0, 2.0, 0.6
    preference1, preference2 = 0.4, 0.9
    total = preference1 * P1 + preference2 * P2
    consumption =
        response(P1, Z, gmax, lambda, preference1, total) +
        response(P2, Z, gmax, lambda, preference2, total)
    @test consumption ≈ gmax * Z * (1 - exp(-lambda * total))
    @test iszero(response(0.0, Z, gmax, lambda, 1.0, 0.0))
    @test iszero(response(P1, Z, gmax, 0.0, 1.0, P1))

    function zooplankton_tendency(coefficient)
        model = construct(
            franks_npz_definition();
            scalar_type=typeof(coefficient),
            parameter_overrides=(ivlev_coefficient=[coefficient],),
        )
        return model(Val(:Z_1), 0, 0, 0, 0, 2.0, P1, Z, 100.0)
    end
    @test ForwardDiff.derivative(zooplankton_tendency, lambda) ≈
        p.assimilation * gmax * Z * P1 * exp(-lambda * P1)

    @test_throws ArgumentError construct(
        franks_npz_definition(); parameter_overrides=(ivlev_coefficient=[-0.1],)
    )
end
