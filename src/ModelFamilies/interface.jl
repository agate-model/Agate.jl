export default_components
export default_processes
export plankton_roles
export ModelSetting
export setting_definitions

"""A configurable scientific property of a model family.

`ModelSetting` stores a default value and validation domain for model-level properties that
affect the realized model but are not parameters of an individual biological process, such as
carbon-to-nitrogen or chlorophyll-to-nitrogen ratios.
"""
struct ModelSetting{Default}
    default::Default
    domain::Symbol

    function ModelSetting(default::Default, domain::Symbol) where {Default}
        domain in (:any, :finite, :nonnegative, :positive, :unit_interval) || throw(
            ArgumentError(
                "ModelSetting domain must be :any, :finite, :nonnegative, :positive, or :unit_interval",
            ),
        )
        return new{Default}(default, domain)
    end
end

ModelSetting(default; domain::Symbol=:finite) = ModelSetting(default, domain)

"""Return configurable scientific properties defined by a model family."""
setting_definitions(::AbstractModelFamily) = (;)

"""Map user-facing plankton roles to logical components, e.g. `phytoplankton => :P`."""
function plankton_roles(::AbstractModelFamily)
    return throw(
        ArgumentError(
            "No method `plankton_roles(family)` is defined for this model family."
        ),
    )
end

"""Canonical logical components for a named model family.

Returns a named collection whose keys are stable model component identities and
whose values describe intrinsic component structure.
"""
function default_components(::AbstractModelFamily)
    return throw(
        ArgumentError(
            "No method `default_components(family)` is defined for this model family."
        ),
    )
end

"""Canonical named scientific processes for a named model family.

The keys are stable process-instance identities. Process declarations describe
scientific topology and are canonicalized before runtime realization.
"""
function default_processes(::AbstractModelFamily)
    return throw(
        ArgumentError(
            "No method `default_processes(family)` is defined for this model family."
        ),
    )
end

"""
    production_processes(owner)

Optional scientific mapping for separately represented photosynthesis and respiration.
Return named tuples of process names and signed unit coefficients, e.g.
`(NPP=(fixation=1, respiration=-1), Photosynthesis=(fixation=1,),
Respiration=(respiration=1,))`. Each mapped gross rate must be in the reference
biomass units of its `plankton` participant. Define this method for a model family
when its growth laws do not already represent net photosynthetic production. Mappings
are validated during construction. Direct definitions can supply `production_mapping`
to `construct` in the same format.
"""
production_processes(owner) = (;)
