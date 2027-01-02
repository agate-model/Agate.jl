export component_definitions
export process_definitions
export plankton_roles
export ModelSetting
export setting_definitions
export select_variant
export default_plankton_pfts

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

"""Select a named scientific variant of a model family at construction time.

External packages extend `select_variant(::MyFamily, ::Val{:alternative})` to return
an `AbstractModelFamily` providing the selected components, processes, parameters, and
settings. Selected providers retain the same `Construction.family_id` as the base family.
The default variant uses the given family unchanged.
"""
select_variant(family::AbstractModelFamily, ::Val{:default}) = family
function select_variant(family::AbstractModelFamily, ::Val{Name}) where {Name}
    return throw(ArgumentError("unknown model variant $(repr(Name)) for $(typeof(family))"))
end

"""Optional named PFT defaults for a model family, keyed by logical plankton component.

Return a nested `NamedTuple` such as `(P=(small=[2.0], large=[10.0]), Z=(grazer=[20.0],))`.
Use `(count=2,)` in place of a diameter list for two unsized populations.
Absent groups fall back to the component's `size_structure` or `count`, if specified.
The default empty mapping means that the family has no named PFT defaults.
"""
default_plankton_pfts(::AbstractModelFamily) = (;)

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
function component_definitions(::AbstractModelFamily)
    return throw(
        ArgumentError(
            "No method `component_definitions(family)` is defined for this model family."
        ),
    )
end

"""Canonical named scientific processes for a named model family.

The keys are stable process-instance identities. Process declarations describe
scientific topology and are canonicalized before runtime realization.
"""
function process_definitions(::AbstractModelFamily)
    return throw(
        ArgumentError(
            "No method `process_definitions(family)` is defined for this model family."
        ),
    )
end
