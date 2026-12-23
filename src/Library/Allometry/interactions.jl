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
struct PalatabilityPreyParameters{T1<:Number,T2<:Number}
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
struct PalatabilityPredatorParameters{T1<:Number,T2<:Number,T3<:Number}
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
@inline function allometric_scaling_power(a::Number, b::Number, diameter::Number)
    T = promote_type(typeof(float(a)), typeof(float(b)), typeof(float(diameter)))
    r = T(diameter) / T(2)
    volume = (T(4) / T(3)) * T(π) * r^T(3)
    return T(a) * volume^T(b)
end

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
    allometric_palatability_log_gaussian(prey, predator; maximum_palatability=1,
                                         minimum_palatability=0, minimum_diameter_ratio=0)

Evaluate a Gaussian preference in log volume ratio with prey protection.

!!! formulation
    ```math
    r = d_{\\mathrm{pred}} / d_{\\mathrm{prey}}, \\qquad
    p = A(1-P) \\exp\\left[-\\beta\\left(3\\ln(r/r^*)\\right)^2\\right].
    ```

    The factor three converts the positive diameter ratios ``r`` and ``r^*``
    to log volume space. The predator's specificity ``\\beta \\ge 0`` sets
    the width. At zero specificity all eligible prey have preference
    ``A(1-P)``, where ``A`` is `maximum_palatability` and ``P`` is prey protection.

Return zero when ``r`` is below `minimum_diameter_ratio` or ``p`` is below
`minimum_palatability`. Both cutoffs are inclusive at equality.
"""
@inline function allometric_palatability_log_gaussian(
    prey::PalatabilityPreyParameters,
    predator::PalatabilityPredatorParameters;
    maximum_palatability=1,
    minimum_palatability=0,
    minimum_diameter_ratio=0,
)
    ratio = predator.diameter / prey.diameter
    distance = 3 * log(ratio / predator.optimum_predator_prey_ratio)
    peak = maximum_palatability * (one(prey.protection) - prey.protection)
    palatability = peak * exp(-predator.specificity * distance^2)
    if ratio < minimum_diameter_ratio || palatability < minimum_palatability
        return zero(palatability)
    end
    return palatability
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
        [diameters[i] for i in consumer_indices],
        [diameters[i] for i in prey_indices],
        T[optimum_predator_prey_ratio[i] for i in consumer_indices],
        T[specificity[i] for i in consumer_indices],
        T[protection[i] for i in prey_indices],
        palatability_fn,
    )
end

# Both full-SizeClass and role-indexed inputs use the same numerical kernel.
function _palatability_matrix(
    consumers, prey, ratios, specificity, protection, palatability_fn
)
    # Broadcast consumer columns against prey rows without indexing individual traits.
    return broadcast(
        consumers, ratios, specificity, reshape(prey, 1, :), reshape(protection, 1, :)
    ) do predator_diameter, ratio, specificity, prey_diameter, protection
        predator = PalatabilityPredatorParameters(predator_diameter, ratio, specificity)
        resource = PalatabilityPreyParameters(prey_diameter, protection)
        return oftype(ratio, palatability_fn(resource, predator))
    end
end
