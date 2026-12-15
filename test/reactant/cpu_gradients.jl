import CUDA
using Adapt, Agate, Enzyme, Oceananigans, OceanBioME, Reactant, Test
using Agate.Library.Allometry: AllometricParam, PowerLaw, SplitPowerLaw
using Agate.Parameters: DiameterIndexedVectorDefault
using Agate.Runtime: realize_parameters
using Oceananigans.Fields: interior

include("growth.jl")
Reactant.set_default_backend("cpu")

growth_rate(rate) = rate
function growth_rate(prefactor, exponent)
    law = AllometricParam(PowerLaw(); prefactor, exponent)
    return DiameterIndexedVectorDefault(law; default=0)
end

function growth_parameters(values, selection)
    definition = np_growth_definition(growth_rate(values...))
    bgc = Agate.Construction.construct(definition; scalar_type=Float32)
    return active_parameters(bgc; maximum_growth_rate=selection)
end

function terminal_biomass!(model)
    for step in 1:6
        step_growth!(model, step)
    end
    return sum(interior(model.tracers.P_1))
end

# Rebuild an ordinary Float64 model on each side of the difference.
function growth_reference(inputs, steps)
    function biomass(values)
        rate = growth_rate(values...)
        model = growth_column(CPU(), rate; wrapped=false, FT=Float64)
        start_growth!(model)
        return terminal_biomass!(model)
    end
    x = Float64.(inputs)
    function central(i, h)
        δ = zero(x)
        δ[i] = h
        return (biomass(x + δ) - biomass(x - δ)) / (2h)
    end
    fd = [central(i, steps[i] / scale) for i in eachindex(x), scale in (1, 2)]
    return biomass(x), fd
end

function active_biomass!(inputs, model, parameter_map)
    set_growth_rates!(model, parameter_map(inputs))
    return terminal_biomass!(model)
end

# Initial conditions are fixed. Differentiate the parameter map and all six steps.
function forward_biomass!(inputs, direction, model, parameter_map)
    start_growth!(model)
    return Enzyme.autodiff(
        Enzyme.set_runtime_activity(Enzyme.ForwardWithPrimal),
        active_biomass!,
        Enzyme.Duplicated,
        Enzyme.Duplicated(inputs, direction),
        Enzyme.Duplicated(model, Enzyme.make_zero(model)),
        Enzyme.Const(parameter_map),
    )
end

function reverse_biomass!(inputs, model, parameter_map)
    start_growth!(model)
    mode = Enzyme.set_runtime_activity(Enzyme.set_strong_zero(Enzyme.ReverseWithPrimal))
    result = Enzyme.gradient(
        mode, active_biomass!, inputs, model, Enzyme.Const(parameter_map)
    )
    return result.val, first(result.derivs)
end

function check_gradients(arch, active, expected, fd; wrapped)
    values = active.values
    rate = only(realize_parameters(active, values))
    model = growth_column(arch, rate; wrapped, active_rate=true)
    parameter_map = active.parameter_map
    buffer(x) = arch isa ReactantState ? Reactant.to_rarray(x) : copy(x)
    inputs = buffer(values)
    if arch isa ReactantState
        # Transfer only the numerical map and buffers. Selection metadata stays on the host.
        parameter_map = Reactant.to_rarray(parameter_map)
        seed = buffer(zero(values))
        reverse! = Reactant.@compile raise = true raise_first = true sync = true reverse_biomass!(
            inputs, model, parameter_map
        )
        forward! = Reactant.@compile raise = true raise_first = true sync = true forward_biomass!(
            inputs, seed, model, parameter_map
        )
    else
        reverse!, forward! = reverse_biomass!, forward_biomass!
    end

    value, gradient = reverse!(inputs, model, parameter_map)
    @test Float64(value) ≈ expected rtol = 2e-6
    reverse = Array(gradient)
    @testset "$(active.labels[i])" for i in eachindex(values)
        reset!(model.clock)
        direction = zero(values)
        direction[i] = 1
        tangent, primal = forward!(buffer(values), buffer(direction), model, parameter_map)
        @test Float64(primal) ≈ expected rtol = 2e-6
        @test Float64(tangent) ≈ fd[i] rtol = 1e-5
        @test reverse[i] ≈ fd[i] rtol = 1e-5
    end
end

linear_growth(coeffs, diameter) = coeffs.slope * diameter + coeffs.intercept
total_growth(inputs, parameter_map) = sum(parameter_map(inputs))

function total_growth_gradient(inputs, parameter_map)
    result = Enzyme.gradient(
        Enzyme.ReverseWithPrimal, total_growth, inputs, Enzyme.Const(parameter_map)
    )
    return result.val, first(result.derivs)
end

@testset "Allometric laws across size classes" begin
    linear = AllometricParam(linear_growth; slope=0.1, intercept=0.2)
    split = AllometricParam(
        SplitPowerLaw();
        prefactor=0.5,
        breakpoint=4.0,
        small_exponent=0.0,
        large_exponent=1 / 3,
    )
    # The split law gives 0.5 below the breakpoint and 0.5 * diameter / breakpoint above.
    for (law, selection, total, derivative) in
        ((linear, (; slope=true), 2.3, 17.0), (split, (; breakpoint=true), 2.375, -0.46875))
        rate = DiameterIndexedVectorDefault(law; default=0)
        bgc = Agate.Construction.construct(
            np_growth_definition(rate);
            scalar_type=Float32,
            plankton_pfts=(P=(P=[2.0, 5.0, 10.0],),),
        )
        active = active_parameters(bgc; maximum_growth_rate=selection)
        inputs = Reactant.to_rarray(active.values)
        parameter_map = Reactant.to_rarray(active.parameter_map)
        value, gradient = Reactant.@jit total_growth_gradient(inputs, parameter_map)
        @test Float64(value) ≈ total rtol = 1e-6
        @test only(Array(gradient)) ≈ derivative rtol = 1e-6
    end
end

@testset "CPU biomass gradients" begin
    direct = growth_parameters([1.0f-5], (:P_1,))
    mapped = growth_parameters([1.0f-5, -0.25f0], (; prefactor=true, exponent=true))
    @test (length(mapped), length(mapped.runtime_parameters)) == (2, 1)

    # Use a 1% rate perturbation and a 0.001 exponent perturbation, then halve each.
    for (active, steps) in ((direct, (1e-7,)), (mapped, (1e-7, 1e-3)))
        expected, fd = growth_reference(active.values, steps)
        @test all(fd[:, 2] .> 0)
        @test all(isapprox.(fd[:, 1], fd[:, 2]; rtol=1e-6))
        @testset "$arch, wrapped=$wrapped" for arch in (CPU(), ReactantState()),
            wrapped in (false, true)

            check_gradients(arch, active, expected, fd[:, 2]; wrapped)
        end
    end
end
