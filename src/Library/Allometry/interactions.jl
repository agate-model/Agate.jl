# -----------------------------------------------------------------------------
# Palatability + assimilation matrix utilities
# -----------------------------------------------------------------------------

"""
    PalatabilityPreyParameters(diameter, protection)

Prey traits used by allometric palatability kernels.

# Fields
- `diameter`: prey equivalent spherical diameter.
- `protection`: dimensionless prey protection factor, where `0` means no
  protection and `1` means complete protection in the protected palatability
  kernel.
"""
struct PalatabilityPreyParameters{T1<:Real,T2<:Real}
    diameter::T1
    protection::T2
end

"""
    PalatabilityPredatorParameters(diameter, optimum_predator_prey_ratio, specificity)

Predator traits used by allometric palatability kernels.

# Fields
- `diameter`: predator equivalent spherical diameter.
- `optimum_predator_prey_ratio`: preferred predator:prey diameter ratio.
- `specificity`: sharpness of the unimodal prey-size preference.
"""
struct PalatabilityPredatorParameters{T1<:Real,T2<:Real,T3<:Real}
    diameter::T1
    optimum_predator_prey_ratio::T2
    specificity::T3
end

"""
    allometric_scaling_power(a, b, diameter)

Evaluate a power-law allometric scaling against spherical cell volume.

!!! formulation
    ```math
    f(d) = a V(d)^b,
    \\qquad
    V(d) = \\frac{4}{3}\\pi\\left(\\frac{d}{2}\\right)^3
    ```

    where ``d`` is equivalent spherical diameter, ``V`` is spherical cell volume,
    ``a`` is the prefactor, and ``b`` is the exponent.

# Arguments
- `a`: scale/prefactor parameter.
- `b`: exponent parameter.
- `diameter`: cell equivalent spherical diameter.
"""
@inline function allometric_scaling_power(a::Real, b::Real, diameter::Real)
    T = promote_type(typeof(float(a)), typeof(float(b)), typeof(float(diameter)))
    return _power_law(T(a), T(b), _cell_volume(T(diameter)))
end

@inline function _cell_volume(diameter::T) where {T}
    r = diameter / T(2)
    return (T(4) / T(3)) * T(π) * r^T(3)
end

@inline _power_law(a, b, volume) = a .* volume .^ b

"""
    allometric_palatability_unimodal(prey, predator)

Compute unimodal allometric palatability from predator and prey diameters.

!!! formulation
    ```math
    \\eta = \\left[1 + \\left(\\frac{d_{pred}}{d_{prey}} - \\rho^*\\right)^2\\right]^{-\\sigma}
    ```

    where ``d_{pred}`` and ``d_{prey}`` are predator and prey diameters,
    ``\\rho^*`` is the optimum predator:prey diameter ratio, and ``\\sigma`` is
    the specificity parameter.

# Arguments
- `prey`: `PalatabilityPreyParameters(diameter, protection)`.
- `predator`: `PalatabilityPredatorParameters(diameter, optimum_predator_prey_ratio, specificity)`.
"""
@inline function allometric_palatability_unimodal(
    prey::PalatabilityPreyParameters, predator::PalatabilityPredatorParameters
)
    ratio = predator.diameter / prey.diameter
    width = one(ratio) + (ratio - predator.optimum_predator_prey_ratio)^2
    return one(width) / width^predator.specificity
end

"""
    allometric_palatability_unimodal_protection(prey, predator)

Compute unimodal size-based palatability with multiplicative prey protection:

```math
\\begin{aligned}
r &= \\frac{d_{\\mathrm{pred}}}{d_{\\mathrm{prey}}}, \\\\
\\eta &= (1-p)\\left[1+(r-\\rho^*)^2\\right]^{-\\sigma}.
\\end{aligned}
```

``d_{\\mathrm{pred}}`` and ``d_{\\mathrm{prey}}`` are predator and prey diameters,
``\\rho^*`` is the preferred predator-to-prey diameter ratio,
``\\sigma`` is specificity, and ``p`` is `prey.protection`.
Zero protection leaves palatability unchanged; ``p=1`` gives zero palatability.

The size-preference response is an Agate-specific simplification of the
size-dependent grazing formulation used in Darwin3.

!!! note "Domain"
    Protection ``p`` is a fraction in ``[0,1]``, the preferred size ratio
    ``\\rho^*`` is positive, and specificity ``\\sigma`` is nonnegative.
"""
function allometric_palatability_unimodal_protection(
    prey::PalatabilityPreyParameters, predator::PalatabilityPredatorParameters
)
    base = allometric_palatability_unimodal(prey, predator)
    return base * (one(prey.protection) - prey.protection)
end

"""
    palatability_matrix_allometric_axes(T, diameters; optimum_predator_prey_ratio,
                                        specificity, protection,
                                        consumer_indices, prey_indices,
                                        palatability_fn=allometric_palatability_unimodal_protection)

Build a consumer-by-prey palatability matrix from allometric traits.

!!! formulation
    ```math
    M_{ij} = \\eta(prey_j, consumer_i)
    ```

    where ``\\eta`` is `palatability_fn`. Only rows from `consumer_indices` and
    columns from `prey_indices` are materialized, so the returned matrix has size
    `length(consumer_indices) × length(prey_indices)`.

# Arguments
- `T`: scalar type used for the output matrix and trait values.
- `diameters`: full ordered diameter collection indexed by model SizeClass.
- `optimum_predator_prey_ratio`: full vector of predator optimum ratios.
- `specificity`: full vector of predator specificity parameters.
- `protection`: full vector of prey protection parameters.
- `consumer_indices`: source indices for matrix rows.
- `prey_indices`: source indices for matrix columns.
- `palatability_fn`: callable mapping prey and predator trait structs to a scalar.
"""
function palatability_matrix_allometric_axes(
    ::Type{T},
    diameters;
    optimum_predator_prey_ratio::AbstractVector{T},
    specificity::AbstractVector{T},
    protection::AbstractVector{T},
    consumer_indices,
    prey_indices,
    palatability_fn=allometric_palatability_unimodal_protection,
) where {T<:Real}
    n = length(diameters)
    for (name, values) in (
        (:optimum_predator_prey_ratio, optimum_predator_prey_ratio),
        (:specificity, specificity),
        (:protection, protection),
    )
        length(values) == n || throw(ArgumentError("$name must match diameters length $n"))
    end
    _validate_indices(consumer_indices, n, :consumer_indices)
    _validate_indices(prey_indices, n, :prey_indices)
    return _palatability_matrix(
        T,
        map(i -> diameters[i], consumer_indices),
        map(i -> diameters[i], prey_indices),
        T[optimum_predator_prey_ratio[i] for i in consumer_indices],
        T[specificity[i] for i in consumer_indices],
        T[protection[i] for i in prey_indices],
        palatability_fn,
    )
end

# Both full-SizeClass and role-indexed inputs use the same numerical kernel.
function _palatability_matrix(
    ::Type{T}, consumers, prey, ratios, specificity, protection, palatability_fn
) where {T<:Real}
    M = zeros(T, length(consumers), length(prey))
    @inbounds for i in eachindex(consumers)
        predator = PalatabilityPredatorParameters(consumers[i], ratios[i], specificity[i])
        for j in eachindex(prey)
            resource = PalatabilityPreyParameters(prey[j], protection[j])
            M[i, j] = palatability_fn(resource, predator)
        end
    end
    return M
end
