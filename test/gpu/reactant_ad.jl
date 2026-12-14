# Exploratory GPU trajectory differentiation through Agate, OceanBioME, and Oceananigans.
# Uses ReactantState(), following Oceananigans' Enzyme/Reactant integration example.
using Adapt, Agate, CUDA, Enzyme, OceanBioME, Oceananigans, Reactant, Test
using Oceananigans.Architectures: ReactantState
using Oceananigans.Fields: interior
using Oceananigans.Models: reset!

CUDA.functional() || error("CUDA GPU is unavailable")
Reactant.set_default_backend("gpu")

# The biological model matches the minimal growth model in the CPU host-AD test.
function growth_definition(rate)
    return Agate.ModelDefinition(;
        components=(
            N=Agate.Components.Pool(:nitrogen),
            P=Agate.Components.Plankton(;
                states=(nitrogen=:nitrogen,),
                reference_state=:nitrogen,
                size_structure=[2.0],
            ),
        ),
        processes=(
            growth=Agate.Processes.Growth(;
                plankton=:P,
                reference_resource=:N,
                bindings=(maximum_rate=:maximum_growth_rate,),
            ),
        ),
        parameter_definitions=(maximum_growth_rate=Agate.Parameters.Parameter(rate),),
    )
end

function endpoint!(rates, model)
    # Reactant traces the active parameter into the compiled Agate tendency.
    runtime = model.biogeochemistry.underlying_biogeochemistry
    copyto!(runtime.parameters.p, rates)
    reset!(model)
    set!(model; N=1.0f0, P_1=0.1f0)
    for _ in 1:6
        time_step!(model, 300.0f0)
    end
    return sum(interior(model.tracers.P_1))
end

function endpoint_and_gradient!(rates, model)
    mode = Enzyme.set_strong_zero(Enzyme.ReverseWithPrimal)
    return Enzyme.gradient(mode, endpoint!, rates, model)
end

@testset "Reactant GPU: Agate / OceanBioME trajectory gradient" begin
    rate = 1.0f-5
    grid = RectilinearGrid(
        ReactantState(), Float32; size=4, z=(-4.0f0, 0.0f0), topology=(Flat, Flat, Bounded)
    )
    bgc = Agate.Construction.construct(growth_definition(rate); grid)
    active = Agate.Runtime.active_parameters(bgc; maximum_growth_rate=(:P_1,))
    runtime = Agate.Runtime.parameterized(bgc, Float32[rate]; active_parameters=active)
    # Agate metadata describes construction and introspection, not the numerical RHS.
    # The existing Adapt contract drops it before Reactant traces runtime arrays.
    runtime = Reactant.to_rarray(Adapt.adapt(Array, runtime))
    model = HydrostaticFreeSurfaceModel(
        grid;
        biogeochemistry=OceanBioME.Biogeochemistry(runtime),
        free_surface=Oceananigans.Models.ExplicitFreeSurface(),
    )

    rates = Reactant.to_rarray(Float32[rate])
    @info "Compiling GPU host trajectory"
    compiled_endpoint = Reactant.@compile raise = true raise_first = true sync = true endpoint!(
        rates, model
    )
    @info "Compiling GPU host trajectory gradient"
    compiled_gradient = Reactant.@compile raise = true raise_first = true sync = true endpoint_and_gradient!(
        rates, model
    )

    value(x) = Float64(compiled_endpoint(Reactant.to_rarray(Float32[x]), model))
    finite_difference(h) = (value(rate + h) - value(rate - h)) / (2h)
    result = compiled_gradient(rates, model)
    ad = Float64(only(collect(result.derivs[1])))
    fd = finite_difference(1.0f-6)
    fd_half = finite_difference(5.0f-7)

    @info "GPU Oceananigans trajectory sensitivity" primal = Float64(result.val) ad fd fd_half
    @test ad > 0
    @test isapprox(fd, fd_half; rtol=2e-2)
    @test isapprox(ad, fd_half; rtol=2e-2)
end
