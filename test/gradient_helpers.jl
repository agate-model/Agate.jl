function reverse_gradient(objective, inputs)
    gradient = zero(inputs)
    Enzyme.autodiff(
        Enzyme.set_runtime_activity(Enzyme.Reverse),
        Enzyme.Const(objective),
        Enzyme.Active,
        Enzyme.Duplicated(copy(inputs), gradient),
    )
    return gradient
end

# Differentiate a weighted runtime vector without compiling an ODE adjoint.
function weighted_parameters(input_values, parameter_map, weights)
    return sum(parameter_map(input_values) .* weights)
end

function parameter_map_gradient(
    input_values,
    parameter_map,
    weights;
    mode=Enzyme.set_runtime_activity(Enzyme.ReverseWithPrimal),
)
    return Enzyme.gradient(
        mode,
        weighted_parameters,
        copy(input_values),
        Enzyme.Const(parameter_map),
        Enzyme.Const(weights),
    ).derivs[1]
end

function central_difference(f, inputs, i, h)
    plus, minus = copy(inputs), copy(inputs)
    plus[i] += h
    minus[i] -= h
    return (f(plus) - f(minus)) / (2h)
end

function input_finite_difference(f, inputs; steps=fill(1e-5, length(inputs)))
    return [central_difference(f, inputs, i, steps[i]) for i in eachindex(inputs)]
end
