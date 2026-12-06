"""Abstract supertype for canonical diameter specifications."""
abstract type AbstractDiameterSpecification end

"""A canonical diameter specification defined by explicit SizeClass diameters."""
struct DiameterListSpecification{Diameters<:AbstractVector} <: AbstractDiameterSpecification
    diameters::Diameters
end

"""A canonical diameter specification defined by a SizeClass count, bounds, and spacing rule."""
struct DiameterRangeSpecification{Count<:Integer,MinDiameter,MaxDiameter} <:
       AbstractDiameterSpecification
    n::Count
    min_diameter::MinDiameter
    max_diameter::MaxDiameter
    spacing::Symbol
end

function _validate_diameter_values(values, path::AbstractString)
    isempty(values) && throw(ArgumentError("$path must define at least one SizeClass"))
    for (i, value) in pairs(values)
        value isa Real && !(value isa Bool) ||
            throw(ArgumentError("$path[$i] must be a real number"))
        isfinite(value) || throw(ArgumentError("$path[$i] must be finite; got $value"))
        value > zero(value) ||
            throw(ArgumentError("$path[$i] must be positive; got $value"))
    end
    return nothing
end

"""Canonicalize and validate one diameter input.

Authoring uses an explicit vector or `(n, min_esd, max_esd, spacing)` NamedTuple. Explicit
vectors are canonicalized by ascending diameter so authored vector order does not define
SizeClass identity. Canonical `DiameterListSpecification` and `DiameterRangeSpecification`
values are also accepted for internal reuse and recipe replay.
"""
function _canonicalize_diameter_list(diameters, path::AbstractString)
    _validate_diameter_values(diameters, path)
    ordered = sort(collect(diameters))
    return (; n=length(ordered), specification=DiameterListSpecification(ordered))
end

function canonicalize_diameters(diameters::AbstractVector; path::AbstractString="diameters")
    return _canonicalize_diameter_list(diameters, path)
end

function canonicalize_diameters(spec::NamedTuple; path::AbstractString="diameters")
    required = (:n, :min_esd, :max_esd, :spacing)
    issetequal(keys(spec), required) || throw(
        ArgumentError("$path must define exactly `n`, `min_esd`, `max_esd`, and `spacing`"),
    )
    return _canonicalize_diameter_range(
        spec.n, spec.min_esd, spec.max_esd, spec.spacing; path
    )
end

function canonicalize_diameters(
    spec::DiameterListSpecification; path::AbstractString="diameters"
)
    return _canonicalize_diameter_list(spec.diameters, path)
end

function canonicalize_diameters(
    spec::DiameterRangeSpecification; path::AbstractString="diameters"
)
    return _canonicalize_diameter_range(
        spec.n, spec.min_diameter, spec.max_diameter, spec.spacing; path
    )
end

function canonicalize_diameters(spec; path::AbstractString="diameters")
    return throw(
        ArgumentError("$path has an unsupported diameter specification $(typeof(spec))")
    )
end

function _canonicalize_diameter_range(n, min_diameter, max_diameter, spacing; path)
    n isa Integer && !(n isa Bool) && n >= 2 || throw(
        ArgumentError(
            "$path.n must be an integer >= 2; use an explicit diameter vector for one SizeClass; got $n",
        ),
    )
    min_diameter isa Real && !(min_diameter isa Bool) ||
        throw(ArgumentError("$path.min_esd must be a real number"))
    max_diameter isa Real && !(max_diameter isa Bool) ||
        throw(ArgumentError("$path.max_esd must be a real number"))
    isfinite(min_diameter) ||
        throw(ArgumentError("$path.min_esd must be finite; got $min_diameter"))
    isfinite(max_diameter) ||
        throw(ArgumentError("$path.max_esd must be finite; got $max_diameter"))
    min_diameter > zero(min_diameter) ||
        throw(ArgumentError("$path.min_esd must be positive; got $min_diameter"))
    max_diameter > zero(max_diameter) ||
        throw(ArgumentError("$path.max_esd must be positive; got $max_diameter"))
    max_diameter >= min_diameter || throw(
        ArgumentError(
            "$path requires min_esd <= max_esd; got $min_diameter > $max_diameter"
        ),
    )
    spacing in (:log, :linear) ||
        throw(ArgumentError("$path.spacing must be :log or :linear; got $(repr(spacing))"))
    return (;
        n=Int(n),
        specification=DiameterRangeSpecification(
            Int(n), min_diameter, max_diameter, spacing
        ),
    )
end

function realize_diameters(::Type{T}, spec::DiameterListSpecification) where {T<:Real}
    diameters = T[T(value) for value in spec.diameters]
    _validate_diameter_values(diameters, "realized diameters")
    return diameters
end

function realize_diameters(::Type{T}, spec::DiameterRangeSpecification) where {T<:Real}
    n = Int(spec.n)
    min_d = T(spec.min_diameter)
    max_d = T(spec.max_diameter)
    if spec.spacing === :log
        log_min = log(min_d)
        step = (log(max_d) - log_min) / T(n - 1)
        diameters = T[exp(log_min + T(i - 1) * step) for i in 1:n]
    else
        step = (max_d - min_d) / T(n - 1)
        diameters = T[min_d + T(i - 1) * step for i in 1:n]
    end
    _validate_diameter_values(diameters, "realized diameters")
    return diameters
end
