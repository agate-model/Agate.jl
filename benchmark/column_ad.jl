# Both backends differentiate the scientific inputs through the parameter map
# and the full trajectory. The forward selection is a single size preference.
using .OnyxColumn: simulate_profiles!, active_export!

function forward_profiles(model, inputs, parameter_map, settings)
    profiles = similar(inputs, settings.nsteps + 1, model.grid.Nz, 2)
    sensitivity = zero(profiles)
    Enzyme.autodiff(
        Enzyme.set_runtime_activity(Enzyme.Forward),
        simulate_profiles!,
        Enzyme.Const,
        Enzyme.Duplicated(profiles, sensitivity),
        Enzyme.Duplicated(inputs, one.(inputs)),
        Enzyme.Duplicated(model, Enzyme.make_zero(model)),
        Enzyme.Const(parameter_map),
        Enzyme.Const(settings),
    )
    return profiles, sensitivity
end

function adjoint_export(model, inputs, parameter_map, settings)
    mode = Enzyme.set_runtime_activity(Enzyme.set_strong_zero(Enzyme.ReverseWithPrimal))
    result = Enzyme.gradient(
        mode,
        active_export!,
        inputs,
        model,
        Enzyme.Const(parameter_map),
        Enzyme.Const(settings),
    )
    return result.val, inputs .* result.derivs[1] ./ result.val
end
