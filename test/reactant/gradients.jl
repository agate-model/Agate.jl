using Enzyme
using Agate.Library.Allometry: SplitPowerLaw
using Agate.Runtime: realize_parameters

include("../gradient_helpers.jl")

function mortality_tendencies(model)
    args = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 3.0)
    return map(tracer -> model(Val(tracer), args...), (:PON, :DON, :P_1, :P_2))
end

function active_mortality!(inputs, model, parameter_map)
    copyto!(model.parameters.p, parameter_map(inputs))
    return mortality_tendencies(model)
end

function forward_mortality!(inputs, direction, model, parameter_map)
    return Enzyme.autodiff(
        Enzyme.set_runtime_activity(Enzyme.ForwardWithPrimal),
        active_mortality!,
        Enzyme.Duplicated,
        Enzyme.Duplicated(inputs, direction),
        Enzyme.Duplicated(model, Enzyme.make_zero(model)),
        Enzyme.Const(parameter_map),
    )
end

@testset "Mortality routing across size classes" begin
    function build(k)
        share = AllometricParam(mortality_share; half_saturation=k)
        return Agate.Construction.construct(
            TestMortalityFamily(); parameter_overrides=(; share)
        )
    end
    model = build(3.0)
    pon(x) = first(mortality_tendencies(build(only(x))))
    fd = central_difference(pon, [3.0], 1, 1e-5)
    @test fd ≈ -0.25 rtol = 1e-5

    for (selection, derivative) in (((:P_2,), 3.0), ((; half_saturation=true), fd))
        active = active_parameters(model; share=selection)
        inputs = active.values
        rates = realize_parameters(active, inputs)
        bgc = parameterized(model, copy(rates); active_parameters=active)
        args = (inputs, [1.0], Adapt.adapt(Array, bgc), active.parameter_map)
        native = forward_mortality!(args...)
        traced = Reactant.to_rarray(args)
        # A single point has scalar parameter loads. Allow them only while tracing.
        forward! = Reactant.@allowscalar Reactant.@compile sync = true forward_mortality!(
            traced...
        )
        compiled = forward!(traced...)
        for (tangent, primal) in (native, compiled)
            @test all(isapprox.(Float64.(primal), (2.5, 1.5, -1.0, -3.0); rtol=2e-6))
            expected = (derivative, -derivative, 0.0, 0.0)
            @test all(isapprox.(Float64.(tangent), expected; rtol=1e-5))
        end
    end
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
    fd = [
        central_difference(biomass, x, i, steps[i] / scale) for
        i in eachindex(x), scale in (1, 2)
    ]
    return biomass(x), fd
end

function active_biomass!(inputs, model, parameter_map)
    set_growth_rates!(model, parameter_map(inputs))
    return terminal_biomass!(model)
end

# Initial conditions are fixed. Differentiate the parameter map and all six steps.
function forward_biomass!(inputs, direction, model, parameter_map)
    reset!(model)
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
    reset!(model)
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
        value, gradient = Reactant.@jit sync = true total_growth_gradient(
            inputs, parameter_map
        )
        @test Float64(value) ≈ total rtol = 1e-6
        @test only(Array(gradient)) ≈ derivative rtol = 1e-6
    end
end

evaluate_parameter_map(parameter_map, inputs) = parameter_map(inputs)

@testset "Onyx parameter maps" begin
    bgc = Agate.Onyx.construct()
    growth = (; maximum_growth_rate=(; prefactor=true))
    ratio = (; optimum_predator_prey_ratio=(:Z_1,))
    mixed = (; growth..., detritus_remineralization=true)
    with_trait = (;
        growth...,
        maximum_predation_rate=(; prefactor=true),
        detritus_remineralization=true,
        ratio...,
    )
    @testset "$selection" for (selection, n) in
                              ((growth, 2), (ratio, 4), (mixed, 3), (with_trait, 9))
        active = active_parameters(bgc; selection...)
        parameter_map = Reactant.to_rarray(active.parameter_map)
        inputs = Reactant.to_rarray(active.values)
        evaluate = Reactant.@compile sync = true evaluate_parameter_map(
            parameter_map, inputs
        )
        baseline = active.runtime_parameters.values
        @test length(baseline) == n
        @test Array(evaluate(parameter_map, inputs)) ≈ baseline

        # Reuse the executable to detect captured inputs and mutated baselines.
        for i in eachindex(active.values)
            changed = copy(active.values)
            changed[i] *= 1.125
            expected = realize_parameters(active, changed)
            @test expected != baseline
            result = Array(evaluate(parameter_map, Reactant.to_rarray(changed)))
            @test all(isapprox.(result, expected; rtol=1e-10, atol=1e-14))
        end
        @test Array(evaluate(parameter_map, inputs)) ≈ baseline
    end
end

@testset "Biomass gradients" begin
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

include("column.jl")
