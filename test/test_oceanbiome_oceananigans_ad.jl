using Agate
using Enzyme
using OceanBioME
using Oceananigans
using Oceananigans.Architectures: CPU
using Test

# The same parameterized Agate model is stepped directly and through OceanBioME.
function _spatial_ad_endpoint!(p, model, dt, nsteps)
    biology = model.biogeochemistry
    runtime = if hasproperty(biology, :underlying_biogeochemistry)
        biology.underlying_biogeochemistry
    else
        biology
    end
    copyto!(runtime.parameters.p, p)
    for _ in 1:nsteps
        Oceananigans.time_step!(model, dt)
    end
    return model.tracers.P_1[1, 1, 1]
end

@testset "Enzyme through OceanBioME-wrapped Oceananigans" begin
    mu, dt, nsteps = 1e-5, 300.0, 12
    grid = Oceananigans.RectilinearGrid(
        CPU();
        size=1,
        z=(-1, 0),
        topology=(Oceananigans.Flat, Oceananigans.Flat, Oceananigans.Bounded),
    )
    definition = Agate.ModelDefinition(;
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
        parameters=(maximum_growth_rate=Agate.Parameters.Parameter(mu),),
    )
    bgc = Agate.Construction.construct(definition; grid)
    active = Agate.Runtime.active_parameters(bgc; maximum_growth_rate=(:P_1,))

    function make_model(rate, wrapped)
        runtime = Agate.Runtime.parameterized(bgc, [rate]; active_parameters=active)
        biology = wrapped ? OceanBioME.Biogeochemistry(runtime) : runtime
        model = Oceananigans.HydrostaticFreeSurfaceModel(
            grid;
            biogeochemistry=biology,
            free_surface=Oceananigans.Models.ExplicitFreeSurface(),
        )
        Oceananigans.set!(model; N=1.0, P_1=0.1)
        return model
    end
    objective(rate, wrapped) =
        _spatial_ad_endpoint!([rate], make_model(rate, wrapped), dt, nsteps)
    finite_difference(wrapped, h) =
        (objective(mu + h, wrapped) - objective(mu - h, wrapped)) / (2h)

    wrapped = make_model(mu, true)
    @test hasproperty(wrapped.biogeochemistry, :underlying_biogeochemistry)
    mode = Enzyme.set_runtime_activity(Enzyme.set_strong_zero(Enzyme.ReverseWithPrimal))
    result = Enzyme.gradient(
        mode, _spatial_ad_endpoint!, [mu], wrapped, Enzyme.Const(dt), Enzyme.Const(nsteps)
    )
    gradient = only(result.derivs[1])

    wrapped_fd = finite_difference(true, 1e-7)
    @test isapprox(objective(mu, true), objective(mu, false); rtol=1e-12)
    @test wrapped_fd > 0 # More growth increases terminal phytoplankton biomass.
    @test isapprox(wrapped_fd, finite_difference(true, 5e-8); rtol=1e-4)
    @test isapprox(wrapped_fd, finite_difference(false, 1e-7); rtol=1e-10)
    @test isapprox(gradient, wrapped_fd; rtol=1e-5)

    # One forward-mode direction through the same host and numerical objective.
    model = make_model(mu, true)
    tangent = only(
        Enzyme.autodiff(
            Enzyme.set_runtime_activity(Enzyme.Forward),
            _spatial_ad_endpoint!,
            Enzyme.Duplicated,
            Enzyme.Duplicated([mu], [1.0]),
            Enzyme.Duplicated(model, Enzyme.make_zero(model)),
            Enzyme.Const(dt),
            Enzyme.Const(nsteps),
        ),
    )
    @test isapprox(tangent, wrapped_fd; rtol=1e-5)
end
