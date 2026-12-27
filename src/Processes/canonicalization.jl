# Canonical process identity and drivers

function _canonicalize_process(id::Symbol, process, components::NamedTuple)
    process isa AbstractProcess || throw(
        ArgumentError("process :$id must be an AbstractProcess; got $(typeof(process))")
    )
    component_names = keys(components)
    missing_names = unique(
        Tuple(
            reference for reference in _collect_process_component_references(process) if
            !(reference in component_names)
        ),
    )
    isempty(missing_names) ||
        throw(ArgumentError("process :$id references unknown components $missing_names"))
    semantic_facts = process_facts(process, id, components)
    for (source, coupling) in pairs(_flux_couplings(process))
        source in _coupling_sources(process) ||
            throw(ArgumentError("process :$id has no coupling source :$source"))
        _validate_coupled_pools(components, coupling, id)
    end
    for (name, factor) in pairs(factors(process))
        _validate_factor_for_process(id, process, factor, components, (:factors, name))
    end
    return CanonicalProcess(id, process, semantic_facts)
end

function _canonical_processes(processes::NamedTuple, components::NamedTuple)
    names = sort!(collect(keys(processes)); by=String)
    names_tuple = Tuple(names)
    process_values = Tuple(
        _canonicalize_process(name, getproperty(processes, name), components) for
        name in names
    )
    return NamedTuple{names_tuple}(process_values)
end

function _collect_driver_identities!(identities::Vector{Symbol}, factor::AbstractFactor)
    for input in factor_inputs(factor)
        input isa FactorDriver || continue
        input.identity in identities || push!(identities, input.identity)
    end
    for subfactor in values(_resolve_factor_subfactors(factor))
        _collect_driver_identities!(identities, subfactor)
    end
    return nothing
end

_process_drivers(::AbstractProcess) = ()
function _process_drivers(process::Growth{<:Photoacclimation})
    light = formulation(process)
    return (light.driver, light.effective_driver)
end

function _canonical_driver_identities(processes::NamedTuple)
    identities = Symbol[]
    for named in values(processes)
        union!(identities, _process_drivers(named.process))
        for factor in values(factors(named))
            _collect_driver_identities!(identities, factor)
        end
        for entry in _route_factors(named)
            _collect_driver_identities!(identities, entry.factor)
        end
    end
    sort!(identities; by=String)
    return Tuple(identities)
end

# Parameter definition and binding resolution

function _resolve_binding_target(
    bindings::NamedTuple, requirement::ParameterRequirement, qualifier
)
    explicit = hasproperty(bindings, requirement.name)
    value = explicit ? getproperty(bindings, requirement.name) : requirement.name
    !isnothing(requirement.qualify) &&
        isnothing(qualifier) &&
        throw(
            ArgumentError(
                "parameter requirement :$(requirement.name) requires qualifier :$(requirement.qualify), but no qualifier context was resolved",
            ),
        )
    value isa Symbol && return value, explicit, nothing

    value isa NamedTuple || throw(
        ArgumentError(
            "binding :$(requirement.name) must be a parameter Symbol or one-level qualifier NamedTuple",
        ),
    )
    isnothing(requirement.qualify) && throw(
        ArgumentError(
            "binding :$(requirement.name) uses a qualifier map but the requirement is unqualified",
        ),
    )
    qualifier isa Qualifier && qualifier.axis === requirement.qualify || throw(
        ArgumentError(
            "binding :$(requirement.name) requires qualifier :$(requirement.qualify)"
        ),
    )
    qualifier_value = qualifier.value
    hasproperty(value, qualifier_value) || throw(
        ArgumentError(
            "binding :$(requirement.name) has no entry for qualifier :$qualifier_value"
        ),
    )
    parameter = getproperty(value, qualifier_value)
    parameter isa Symbol || throw(
        ArgumentError(
            "binding :$(requirement.name) qualifier :$qualifier_value must map to a parameter Symbol",
        ),
    )
    return parameter, true, keys(value)
end

function _collect_process_parameter_uses(processes::NamedTuple, components)
    uses = Any[]
    seen = Set{Any}()
    names = keys(processes)
    refs = NamedTuple{names}(
        Tuple(
            _collect_process_binding_refs!(uses, seen, named, components) for
            named in values(processes)
        ),
    )
    return uses, refs
end

function _resolve_parameter_definitions(definitions)
    isnothing(definitions) && return nothing, Set{Symbol}()
    definitions isa NamedTuple || throw(
        ArgumentError(
            "model parameters must be a NamedTuple of Parameter or ConstructionParameter values",
        ),
    )
    all(
        parameter -> parameter isa Union{Parameter,ConstructionParameter},
        values(definitions),
    ) || throw(
        ArgumentError(
            "model parameters must contain only Parameter or ConstructionParameter values",
        ),
    )

    names = Tuple(sort!(collect(keys(definitions)); by=String))
    definitions = NamedTuple{names}(Tuple(getproperty(definitions, name) for name in names))
    definition_set = Set(names)

    dependency_names = Set{Symbol}()
    for (name, parameter) in pairs(definitions)
        default = parameter.default
        default isa DerivedDefault || continue
        for dependency in default.deps
            dependency in definition_set || throw(
                ArgumentError(
                    "parameter :$name default depends on undeclared parameter :$dependency",
                ),
            )
            dependency_default = getproperty(definitions, dependency).default
            dependency_default isa DerivedDefault && throw(
                ArgumentError(
                    "parameter :$name default depends on derived parameter :$dependency; " *
                    "DerivedDefault dependencies must be non-derived parameters",
                ),
            )
            push!(dependency_names, dependency)
        end
    end
    return definitions, dependency_names
end

function _parameter_binding(use)
    return ParameterBinding(
        use.process,
        use.path,
        use.requirement_name,
        use.axes,
        use.axis_components,
        use.parameter,
        use.domain,
    )
end

function _resolve_parameter_bindings(
    uses::Vector, definitions, dependency_names::Set{Symbol}
)
    for use in uses
        isnothing(use.binding_qualifiers) && continue
        consumed = Tuple(
            other.qualifier.value for other in uses if other.process === use.process &&
                other.path == use.path &&
                other.requirement_name === use.requirement_name &&
                other.qualifier isa Qualifier
        )
        extra = Tuple(key for key in use.binding_qualifiers if !(key in consumed))
        isempty(extra) || throw(
            ArgumentError(
                "binding :$(use.requirement_name) has unused qualifier entries $extra"
            ),
        )
    end

    if isnothing(definitions)
        return ParameterBinding[_parameter_binding(use) for use in uses]
    end

    definition_names = Set(keys(definitions))
    for use in uses
        use.parameter in definition_names || throw(
            ArgumentError(
                "inline binding for process :$(use.process) path $(use.path) requirement :$(use.requirement_name) " *
                "qualifier $(use.qualifier) names undeclared parameter :$(use.parameter)",
            ),
        )
    end

    by_parameter = Dict{Symbol,Vector{Any}}()
    for use in uses
        push!(get!(by_parameter, use.parameter, Any[]), use)
    end
    for (parameter, parameter_uses) in by_parameter
        if length(parameter_uses) > 1 && any(use -> !use.explicit, parameter_uses)
            locations = Tuple(
                (
                    process=use.process,
                    path=use.path,
                    requirement_name=use.requirement_name,
                    qualifier=use.qualifier,
                ) for use in parameter_uses
            )
            throw(
                ArgumentError(
                    "parameter :$parameter is implicitly bound by multiple parameter requirements $locations; " *
                    "bind every shared use explicitly",
                ),
            )
        end
        required_axes = unique(Tuple(use.axes for use in parameter_uses))
        length(required_axes) == 1 || throw(
            ArgumentError(
                "parameter :$parameter is bound to requirements with incompatible semantic axes $(Tuple(required_axes))",
            ),
        )
        required_domains = unique(Tuple(use.domain for use in parameter_uses))
        # Positive values also satisfy a nonnegative requirement; both domains are
        # enforced when realizing or updating the shared parameter.
        compatible_domains =
            length(required_domains) == 1 ||
            all(d -> d in (:positive, :nonnegative), required_domains)
        compatible_domains || throw(
            ArgumentError(
                "parameter :$parameter is bound to requirements with incompatible scientific domains $(Tuple(required_domains))",
            ),
        )
    end

    for (name, parameter) in pairs(definitions)
        parameter_uses = get(by_parameter, name, Any[])
        if parameter isa ConstructionParameter
            isempty(parameter_uses) || throw(
                ArgumentError(
                    "ConstructionParameter :$name is construction-only and cannot bind to a process requirement; use Parameter for runtime process parameters",
                ),
            )
            name in dependency_names || throw(
                ArgumentError(
                    "ConstructionParameter :$name must be used by at least one DerivedDefault",
                ),
            )
        else
            isempty(parameter_uses) && throw(
                ArgumentError(
                    "Parameter :$name is not bound to a process requirement; use ConstructionParameter for construction-only DerivedDefault inputs",
                ),
            )
        end
    end

    return ParameterBinding[_parameter_binding(use) for use in uses]
end

function _attach_binding_refs(processes::NamedTuple, refs::NamedTuple)
    names = keys(processes)
    return NamedTuple{names}(
        Tuple(
            begin
                named = getproperty(processes, name)
                CanonicalProcess(
                    named.id, named.process, named.semantic_facts, getproperty(refs, name)
                )
            end for name in names
        ),
    )
end

# Each implicit element is bound exactly once, independently of processes. Reuse the
# same parameter plan as process-owned requirements, including its plankton/size-class axis.
function _append_component_composition_uses!(uses::Vector{Any}, components::NamedTuple)
    names = keys(components)
    refs = NamedTuple{names}(
        Tuple(
            begin
                component = getproperty(components, name)
                ratios = component isa Plankton ? composition(component) : NamedTuple()
                NamedTuple{keys(ratios)}(
                    Tuple(
                        begin
                            push!(
                                uses,
                                (;
                                    process=:components,
                                    path=(name, :composition),
                                    requirement_name=element,
                                    qualifier=nothing,
                                    axes=(:plankton,),
                                    axis_components=((name,),),
                                    domain=:nonnegative,
                                    parameter=parameter,
                                    explicit=true,
                                    binding_qualifiers=nothing,
                                ),
                            )
                            length(uses)
                        end for (element, parameter) in pairs(ratios)
                    ),
                )
            end for name in names
        ),
    )
    return refs
end

# Complete model canonicalization

"""Canonicalize process identity and resolve inline parameter bindings.

Process instances and parameter definitions are canonicalized by stable identity, so their
declaration order does not change canonical scientific identity. Component order is preserved
within component kinds because `ModelLayout` exposes concrete runtime tracer order. Local
formulation requirements bind directly to stable model parameter names during canonicalization.
"""
function canonicalize_model(definition::ModelDefinition)
    all(component -> component isa Union{Plankton,Pool}, values(definition.components)) ||
        throw(ArgumentError("model components must be Plankton or Pool values"))
    canonical_processes = _canonical_processes(definition.processes, definition.components)
    parameter_definitions, dependency_names = _resolve_parameter_definitions(
        definition.parameter_definitions
    )
    uses, binding_refs = _collect_process_parameter_uses(
        canonical_processes, definition.components
    )
    composition_refs = _append_component_composition_uses!(uses, definition.components)
    bindings = _resolve_parameter_bindings(uses, parameter_definitions, dependency_names)
    bound_processes = _attach_binding_refs(canonical_processes, binding_refs)
    return CanonicalModelDefinition(
        definition.components,
        bound_processes,
        parameter_definitions,
        _canonical_driver_identities(bound_processes),
        bindings,
        composition_refs,
    )
end
