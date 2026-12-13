using Agate
using Agate.Runtime: active_parameters, realize_parameters
using Agate.Library.Allometry: AllometricParam, PowerLaw
using Agate.Parameters: DiameterIndexedVectorDefault, Parameter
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
    return _spatial_endpoint!(model, dt, nsteps)
end

function _spatial_endpoint!(model, dt, nsteps)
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
    law(prefactor, exponent) = AllometricParam(PowerLaw(); prefactor, exponent)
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
        parameters=(;
            maximum_growth_rate=Parameter(
                DiameterIndexedVectorDefault(law(mu, 0.0); default=0)
            ),
        ),
    )
    bgc = Agate.Construction.construct(definition; grid)
    scientific = active_parameters(
        bgc; maximum_growth_rate=(; prefactor=true, exponent=true)
    )
    p = realize_parameters(scientific, scientific.values)
    runtime() = Agate.Runtime.parameterized(
        bgc, copy(p); active_parameters=scientific.runtime_parameters
    )
    function make_model(biology, wrapped)
        biology = wrapped ? OceanBioME.Biogeochemistry(biology) : biology
        model = Oceananigans.HydrostaticFreeSurfaceModel(
            grid;
            biogeochemistry=biology,
            free_surface=Oceananigans.Models.ExplicitFreeSurface(),
        )
        Oceananigans.set!(model; N=1.0, P_1=0.1)
        return model
    end
    function objective(rate, wrapped)
        ordinary = Agate.Construction.construct(
            definition; grid, parameter_overrides=(; maximum_growth_rate=rate)
        )
        return _spatial_endpoint!(make_model(ordinary, wrapped), dt, nsteps)
    end
    finite_difference(wrapped, h) =
        (objective(mu + h, wrapped) - objective(mu - h, wrapped)) / (2h)

    wrapped = make_model(runtime(), true)
    mode = Enzyme.set_runtime_activity(Enzyme.set_strong_zero(Enzyme.ReverseWithPrimal))
    result = Enzyme.gradient(
        mode,
        _spatial_ad_endpoint!,
        copy(p),
        wrapped,
        Enzyme.Const(dt),
        Enzyme.Const(nsteps),
    )
    gradient = only(result.derivs[1])

    wrapped_fd = finite_difference(true, 1e-7)
    @test isapprox(result.val, objective(mu, false); rtol=1e-12)
    @test wrapped_fd > 0 # More growth increases terminal phytoplankton biomass.
    @test isapprox(wrapped_fd, finite_difference(true, 5e-8); rtol=1e-4)
    @test isapprox(wrapped_fd, finite_difference(false, 1e-7); rtol=1e-10)
    @test isapprox(gradient, wrapped_fd; rtol=1e-5)

    # Propagate one scientific-input direction through the map and the host.
    function realize_parameters!(p, input_values, parameter_map)
        copyto!(p, parameter_map(input_values))
        return nothing
    end
    forward = Enzyme.set_runtime_activity(Enzyme.Forward)
    dp = zero(p)
    Enzyme.autodiff(
        forward,
        realize_parameters!,
        Enzyme.Const,
        Enzyme.Duplicated(p, dp),
        Enzyme.Duplicated(copy(scientific.values), [0.0, 1.0]),
        Enzyme.Const(scientific.parameter_map),
    )
    model = make_model(runtime(), true)
    tangent = only(
        Enzyme.autodiff(
            forward,
            _spatial_ad_endpoint!,
            Enzyme.Duplicated,
            Enzyme.Duplicated(copy(p), dp),
            Enzyme.Duplicated(model, Enzyme.make_zero(model)),
            Enzyme.Const(dt),
            Enzyme.Const(nsteps),
        ),
    )

    # Pull back the same simulation gradient to the scientific inputs.
    weighted_parameters(input_values, parameter_map, weights) =
        sum(parameter_map(input_values) .* weights)
    scientific_gradient = Enzyme.gradient(
        mode,
        weighted_parameters,
        copy(scientific.values),
        Enzyme.Const(scientific.parameter_map),
        Enzyme.Const(result.derivs[1]),
    ).derivs[1]
    h = 1e-4
    exponent_fd = (objective(law(mu, h), true) - objective(law(mu, -h), true)) / (2h)
    @test scientific_gradient[1] ≈ gradient
    @test isapprox(scientific_gradient[2], exponent_fd; rtol=1e-5)
    @test isapprox(tangent, exponent_fd; rtol=1e-5)
end
