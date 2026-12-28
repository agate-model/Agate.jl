"""Temperature-response kernels."""

module Temperature

export q10_temperature_factor, exponential_temperature_factor

"""
    q10_temperature_factor(T, Q10)
    q10_temperature_factor(T, Q10, reference_temperature)

Compute the Q10 temperature factor:

```math
f(T) = Q_{10}^{(T - T_{\\mathrm{ref}})/10}.
```

`T` and `reference_temperature` (``T_{\\mathrm{ref}}``) are in degrees Celsius;
`Q10` is the positive rate multiplier for a temperature increase of 10 degrees.
The two-argument form uses a reference temperature of zero.
"""
@inline q10_temperature_factor(T, Q10, reference_temperature) =
    Q10^((T - reference_temperature) / 10)
@inline q10_temperature_factor(T, Q10) = q10_temperature_factor(T, Q10, zero(T))

"""
    exponential_temperature_factor(T, slope, reference_temperature)

Return the temperature multiplier for a signed slope in °C⁻¹ and temperatures in °C.
"""
@inline exponential_temperature_factor(T, slope, reference_temperature) =
    exp(slope * (T - reference_temperature))

end # module
