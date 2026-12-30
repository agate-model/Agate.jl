# Opt-in because each tracer count and precision compiles a different kernel.
using Agate
using Agate.Components: Pool
using Agate.Diagnostics: Tendency, biogeochemical_fields
using Agate.Parameters: Parameter
using Agate.Processes: Consumption, PreferentialGrazing, Temperature, Q10
using CUDA
using OceanBioME: Biogeochemistry, PrescribedPhotosyntheticallyActiveRadiation
using Oceananigans: CenterField, Clock, RectilinearGrid, compute!, interior, set!
using Oceananigans.Architectures: GPU
using Oceananigans.Biogeochemistry:
    add_biogeochemical_transitions!, required_biogeochemical_tracers
using Test

include("../plankton_models.jl")

function spatial_grazing(grid, ninputs)
    # Two prey, one consumer, detritus and temperature. Only the passive pools vary.
    passive = (; (Symbol(:pool, i) => Pool(:nitrogen) for i in 1:(ninputs - 5))...)
    components = (;
        P=nitrogen_plankton([1.0, 2.0]),
        passive...,
        Z=nitrogen_plankton([10.0]),
        D=Pool(:nitrogen),
    )
    grazing = Consumption(
        PreferentialGrazing();
        consumers=:Z,
        resources=:P,
        unassimilated_products=:D,
        factors=(temperature=Temperature(Q10(:consumer)),),
    )
    parameter_definitions = (
        maximum_rate=Parameter(0.125),
        half_saturation=Parameter(0.5),
        palatability=Parameter([1.0 0.5]),
        assimilation=Parameter([0.25 0.75]),
        q10=Parameter(2.0),
        reference_temperature=Parameter(10.0),
    )
    definition = Agate.ModelDefinition(;
        components, processes=(; grazing), parameter_definitions
    )
    return Agate.Construction.construct(definition; grid)
end

@testset "CUDA spatial evaluation with $ninputs inputs ($FT)" for FT in (Float32, Float64),
    ninputs in (28, 29, 103)

    grid = RectilinearGrid(GPU(), FT; size=(32, 16, 4), extent=(32, 16, 4))
    clock = Clock(; time=zero(FT))
    bgc = spatial_grazing(grid, ninputs)
    names = required_biogeochemical_tracers(bgc)
    tracers = NamedTuple{names}(map(_ -> CenterField(grid), names))
    temperature = CenterField(grid)
    fields = (; temperature, tracers...)
    @test length(fields) == ninputs
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation((; temperature))
    biogeochemistry = Biogeochemistry(bgc; light_attenuation)
    model = (; grid, biogeochemistry, tracers, auxiliary_fields=(;))
    diagnostic = only(biogeochemical_fields(model, Tendency; tracer=:D))
    tendency = CenterField(grid)

    prey = [FT(i + j + k) / 32 for i in 1:32, j in 1:16, k in 1:4]
    set!(tracers.P_1, prey)
    set!(tracers.P_2, FT(2))
    for (stock, degrees) in ((FT(0.5), FT(10)), (FT(1.5), FT(20)))
        set!(tracers.Z_1, stock)
        set!(temperature, degrees)
        set!(tendency, zero(FT))
        add_biogeochemical_transitions!(
            (D=tendency,), biogeochemistry, grid, clock, fields, (:D,)
        )
        compute!(diagnostic)
        # Rejected prey feed detritus. P_2 contributes 0.5 × 2 to available food.
        rate = FT(0.125) * stock * FT(2)^((degrees - 10) / 10)
        expected = @. rate * (FT(0.75) * prey + FT(0.25)) / (FT(1.5) + prey)
        @test all(isapprox.(Array(interior(tendency)), expected))
        @test all(isapprox.(Array(interior(diagnostic)), expected))
    end
end
