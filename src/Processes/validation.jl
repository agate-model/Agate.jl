function _resolve_factor_inputs(factor::AbstractFactor)
    inputs = factor_inputs(factor)
    inputs isa Tuple && all(input -> input isa AbstractFactorInput, inputs) || throw(
        ArgumentError(
            "factor inputs for $(typeof(factor)) must be a Tuple of factor inputs"
        ),
    )
    return inputs
end

function _resolve_factor_subfactors(factor::AbstractFactor)
    subfactors = factor_subfactors(factor)
    subfactors isa NamedTuple ||
        throw(ArgumentError("factor subfactors for $(typeof(factor)) must be a NamedTuple"))
    all(subfactor -> subfactor isa AbstractFactor, values(subfactors)) || throw(
        ArgumentError("factor subfactors for $(typeof(factor)) must be process factors")
    )
    return subfactors
end

function _collect_factor_component_references(factor::AbstractFactor)
    references = Symbol[]
    for input in _resolve_factor_inputs(factor)
        input isa FactorComponent && push!(references, input.component)
        input isa FactorPlanktonState && push!(references, input.reference.plankton)
    end
    for subfactor in values(_resolve_factor_subfactors(factor))
        append!(references, _collect_factor_component_references(subfactor))
    end
    return Tuple(references)
end

function _collect_product_component_references(products::Products)
    return Tuple(
        Iterators.flatten(
            if destination isa ProductTarget
                (_product_pool(destination),)
            else
                map(_product_pool, values(destination))
            end for destination in values(products.destinations)
        ),
    )
end

function _collect_process_component_references(process::AbstractProcess)
    references = Symbol[]
    for values_for_role in values(participants(process))
        append!(references, values_for_role)
    end
    if process isa Growth && !isnothing(process.rate_limit)
        push!(references, process.rate_limit.resource)
    end
    for factor in values(factors(process))
        append!(references, _collect_factor_component_references(factor))
    end
    products = process_products(process)
    isnothing(products) ||
        append!(references, _collect_product_component_references(products))
    return Tuple(references)
end

function _resolve_pool(components, name::Symbol, id::Symbol, label::AbstractString)
    pool = getproperty(components, name)
    pool isa Pool || throw(ArgumentError("process :$id $label :$name must be a Pool"))
    return pool
end

function _factor_element(
    id::Symbol,
    process::AbstractProcess,
    factor::Union{NutrientResponse,NutrientLimitation{CappedSum}},
    components,
    path::Tuple,
)
    if factor isa NutrientResponse{Wroblewski1977} && factor.resource isa Tuple
        throw(
            ArgumentError(
                "process :$id factor path $path requires CappedSum for grouped resources"
            ),
        )
    end
    resource = _resolve_pool(
        components, first(_source_pools(factor)), id, "factor path $path nutrient resource"
    )
    return element(resource)
end

function _factor_element(
    id::Symbol, process::Growth, factor::QuotaResponse, components, path::Tuple
)
    length(process.plankton) == 1 || throw(
        ArgumentError(
            "process :$id QuotaResponse requires Growth with exactly one logical plankton",
        ),
    )
    plankton_name = only(process.plankton)
    target = _resolve_plankton_state(
        components,
        plankton_name,
        factor.variable_state,
        id,
        "quota response variable state",
    )
    reference = _resolve_reference_state(
        components, plankton_name, id, "quota response plankton"
    )
    target.state === reference.state && throw(
        ArgumentError(
            "process :$id quota response variable state :$(factor.variable_state) must differ from " *
            "reference state :$(reference.state)",
        ),
    )
    target_element = _state_element(components, target)
    isnothing(target_element) && throw(
        ArgumentError(
            "process :$id quota response variable state :$(factor.variable_state) must represent an Element",
        ),
    )
    return target_element
end

function _validate_factor_for_process(
    id::Symbol,
    process::AbstractProcess,
    factor::AbstractFactor,
    components::NamedTuple,
    path::Tuple;
    expected_element=nothing,
)
    factor_applicable(process, factor) || throw(
        ArgumentError(
            "process :$id factor path $path $(nameof(typeof(factor))) is not applicable to $(nameof(typeof(process)))",
        ),
    )
    # Process parameter inputs refer to requirements on the enclosing process, independently
    # of the model parameter names chosen by its authored bindings.
    for input in _resolve_factor_inputs(factor)
        if input isa FactorComponent
            hasproperty(components, input.component) || throw(
                ArgumentError(
                    "process :$id factor path $path references unknown component :$(input.component)",
                ),
            )
            factor isa Threshold &&
                _resolve_pool(components, input.component, id, "threshold")
        elseif input isa FactorPlanktonState
            ref = input.reference
            _resolve_plankton_state(
                components, ref.plankton, ref.state, id, "factor path $path"
            )
        end
        input isa FactorProcessRequirement || continue
        requirements = parameter_requirements(process)
        any(
            requirement ->
                requirement.name === input.requirement_name &&
                isnothing(requirement.qualify),
            requirements,
        ) || throw(
            ArgumentError(
                "process :$id factor path $path requires unqualified process parameter " *
                "requirement :$(input.requirement_name), which is not declared by $(nameof(typeof(process)))",
            ),
        )
    end
    subfactors = _resolve_factor_subfactors(factor)
    if factor isa ElementResponse
        factor_element = _factor_element(id, process, factor, components, path)
        isnothing(expected_element) || _validate_element(
            factor_element, expected_element, id, "factor path $path response element"
        )
    end
    for (name, subfactor) in pairs(subfactors)
        _validate_factor_for_process(
            id,
            process,
            subfactor,
            components,
            factor_subfactor_path(path, factor, name);
            expected_element=if factor isa NutrientLimitation{<:Union{Liebig,FrankTNorm}}
                name
            else
                nothing
            end,
        )
    end
    return nothing
end

function _plankton_component(components, name::Symbol, id::Symbol, label::AbstractString)
    hasproperty(components, name) ||
        throw(ArgumentError("process :$id $label references unknown plankton :$name"))
    plankton = getproperty(components, name)
    plankton isa Plankton ||
        throw(ArgumentError("process :$id $label :$name must be a Plankton"))
    return plankton
end

function _resolve_plankton_state(
    components, name::Symbol, state::Symbol, id::Symbol, label::AbstractString
)
    plankton = _plankton_component(components, name, id, label)
    state in states(plankton) ||
        throw(ArgumentError("process :$id $label :$name has no state :$state"))
    return PlanktonStateRef(name, state)
end

function _resolve_reference_state(
    components, name::Symbol, id::Symbol, label::AbstractString
)
    plankton = _plankton_component(components, name, id, label)
    return PlanktonStateRef(name, reference_state(plankton))
end

function _plankton_state_refs(components, name::Symbol, id::Symbol, label::AbstractString)
    plankton = _plankton_component(components, name, id, label)
    return Tuple(PlanktonStateRef(name, state) for state in states(plankton))
end

function _plankton_element_states(
    components, name::Symbol, id::Symbol, label::AbstractString
)
    plankton = _plankton_component(components, name, id, label)
    element_states = Tuple(
        (state_element(plankton, state), PlanktonStateRef(name, state)) for
        state in states(plankton) if !isnothing(state_element(plankton, state))
    )
    return NamedTuple{Tuple(first(pair) for pair in element_states)}(
        Tuple(last(pair) for pair in element_states)
    )
end

function _state_element(components, ref::PlanktonStateRef)
    return state_element(getproperty(components, ref.plankton), ref.state)
end

function _validate_element(actual, expected, id::Symbol, label::AbstractString)
    return actual === expected || throw(
        ArgumentError(
            "process :$id $label has element $(repr(actual)), expected $(repr(expected))"
        ),
    )
end

function _validate_state_elements(components, refs, expected, id, label)
    for ref in refs
        _validate_element(
            _state_element(components, ref),
            expected,
            id,
            "$label :$(ref.plankton).$(ref.state)",
        )
    end
    return nothing
end

function _resolve_authored_bindings(node, requirements)
    bindings = if applicable(authored_parameter_bindings, node)
        authored_parameter_bindings(node)
    else
        isempty(requirements) || throw(
            ArgumentError(
                "$(typeof(node)) declares parameter requirements and must implement `authored_parameter_bindings`",
            ),
        )
        NamedTuple()
    end
    requirement_names = Tuple(requirement.name for requirement in requirements)
    unknown = Tuple(name for name in keys(bindings) if !(name in requirement_names))
    isempty(unknown) || throw(
        ArgumentError(
            "inline bindings contain unknown requirements $unknown; expected $requirement_names",
        ),
    )
    return bindings
end
