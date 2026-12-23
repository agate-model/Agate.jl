# -----------------------------------------------------------------------------
# Palatability + assimilation matrix utilities
# -----------------------------------------------------------------------------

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
@inline function allometric_scaling_power(a::Number, b::Number, diameter::Number)
    T = promote_type(typeof(float(a)), typeof(float(b)), typeof(float(diameter)))
    r = T(diameter) / T(2)
    volume = (T(4) / T(3)) * T(π) * r^T(3)
    return T(a) * volume^T(b)
end

"""
    allometric_palatability_unimodal(prey_diameter, predator_diameter;
                                      optimum_predator_prey_ratio, specificity, protection=0)

Compute unimodal size-based palatability with optional prey protection.

!!! formulation
    ```math
    r = d_{\\mathrm{pred}} / d_{\\mathrm{prey}}, \\qquad
    p = (1-P)\\left[1+(r-\\rho^*)^2\\right]^{-s}.
    ```

    Both diameters must be positive and use the same units. The preferred
    diameter ratio ``\\rho^*`` is `optimum_predator_prey_ratio` (positive),
    ``s`` is `specificity` (nonnegative) and ``P`` is `protection` in [0, 1].
    Zero protection leaves the response unchanged. Full protection gives zero.
"""
@inline function allometric_palatability_unimodal(
    prey_diameter, predator_diameter; optimum_predator_prey_ratio, specificity, protection=0
)
    ratio = predator_diameter / prey_diameter
    width = one(ratio) + (ratio - optimum_predator_prey_ratio)^2
    return (one(width) / width^specificity) * (one(protection) - protection)
end

"""
    allometric_palatability_log_gaussian(prey_diameter, predator_diameter;
                                         optimum_predator_prey_ratio, specificity,
                                         protection=0, maximum_palatability=1,
                                         minimum_palatability=0, minimum_diameter_ratio=0)

Evaluate a Gaussian preference in log volume ratio with prey protection.

!!! formulation
    ```math
    r = d_{\\mathrm{pred}} / d_{\\mathrm{prey}}, \\qquad
    p = A(1-P) \\exp\\left[-\\beta\\left(3\\ln(r/\\rho^*)\\right)^2\\right].
    ```

    Use positive diameters in the same units and a positive preferred diameter
    ratio ``\\rho^*`` (`optimum_predator_prey_ratio`). The factor three converts
    diameter ratios to log volume space. Nonnegative `specificity` ``\\beta``
    sets the width. At zero specificity all eligible prey have preference
    ``A(1-P)``, where ``A`` is the nonnegative `maximum_palatability` and
    ``P`` is `protection` in [0, 1].

Return zero when the actual ratio ``r`` is below `minimum_diameter_ratio` or the
protected value ``p`` is below `minimum_palatability`. Both thresholds are
nonnegative and retain equality.
"""
@inline function allometric_palatability_log_gaussian(
    prey_diameter,
    predator_diameter;
    optimum_predator_prey_ratio,
    specificity,
    protection=0,
    maximum_palatability=1,
    minimum_palatability=0,
    minimum_diameter_ratio=0,
)
    ratio = predator_diameter / prey_diameter
    distance = 3 * log(ratio / optimum_predator_prey_ratio)
    peak = maximum_palatability * (one(protection) - protection)
    palatability = peak * exp(-specificity * distance^2)
    if ratio < minimum_diameter_ratio || palatability < minimum_palatability
        return zero(palatability)
    end
    return palatability
end

"""
    palatability_matrix_allometric_axes(T, diameters; optimum_predator_prey_ratio,
                                        specificity, protection,
                                        consumer_indices, prey_indices,
                                        palatability_rule=allometric_palatability_unimodal)

Build a consumer-by-prey palatability matrix from allometric traits.

!!! formulation
    ```math
    M_{ij} = \\eta(prey_j, consumer_i)
    ```

    where ``\\eta`` is `palatability_rule`. Only rows from `consumer_indices` and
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
- `palatability_rule`: callable returning a scalar for each pair. It receives
  `(prey_diameter, predator_diameter; optimum_predator_prey_ratio, specificity, protection)`.
  Pass a zero protection vector for unprotected prey.
"""
function palatability_matrix_allometric_axes(
    ::Type{T},
    diameters;
    optimum_predator_prey_ratio::AbstractVector{T},
    specificity::AbstractVector{T},
    protection::AbstractVector{T},
    consumer_indices,
    prey_indices,
    palatability_rule=allometric_palatability_unimodal,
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
        [diameters[i] for i in consumer_indices],
        [diameters[i] for i in prey_indices],
        T[optimum_predator_prey_ratio[i] for i in consumer_indices],
        T[specificity[i] for i in consumer_indices],
        T[protection[i] for i in prey_indices],
        palatability_rule,
    )
end

# Both full-SizeClass and role-indexed inputs use the same numerical kernel.
function _palatability_matrix(
    consumers, prey, ratios, specificity, protection, palatability_rule
)
    # Broadcast consumer columns against prey rows without indexing individual traits.
    return broadcast(
        consumers, ratios, specificity, reshape(prey, 1, :), reshape(protection, 1, :)
    ) do predator_diameter, ratio, specificity, prey_diameter, protection
        value = palatability_rule(
            prey_diameter,
            predator_diameter;
            optimum_predator_prey_ratio=ratio,
            specificity,
            protection,
        )
        return oftype(ratio, value)
    end
end
