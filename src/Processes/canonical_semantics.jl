# Canonical model state and process semantic facts

"""Setup-time canonical scientific model definition.

`parameter_bindings` is the single ordered parameter-binding representation. Canonical
processes carry dense references into this vector so setup and lowering do not maintain a
second path-key lookup representation.
"""
struct CanonicalModelDefinition{
    ComponentMap,
    ProcessMap,
    ParameterDefinitions,
    DriverIdentities,
    ParameterBindings,
    CompositionRefs,
}
    components::ComponentMap
    processes::ProcessMap
    parameter_definitions::ParameterDefinitions
    driver_identities::DriverIdentities
    parameter_bindings::ParameterBindings
    composition_refs::CompositionRefs
end

"""Return the canonical external-driver identities required by a canonical model."""
driver_identities(definition::CanonicalModelDefinition) = definition.driver_identities

function _bindings_from_refs(definition::CanonicalModelDefinition, refs::NamedTuple)
    names = keys(refs)
    return NamedTuple{names}(
        Tuple(definition.parameter_bindings[ref] for ref in values(refs))
    )
end

function _coupling_sources(process::Growth)
    return (process.plankton..., participants(process).resource...)
end
_coupling_sources(process::Consumption) = process.resources
_coupling_sources(process::Mortality) = process.plankton

function _validate_coupled_pools(components, target, id)
    for name in (keys(target.gains)..., keys(target.losses)...)
        hasproperty(components, name) ||
            throw(ArgumentError("process :$id references unknown coupled pool :$name"))
        _resolve_pool(components, name, id, "coupled destination")
    end
    return nothing
end

function _resolve_product_pool(components, target, id, label)
    primary = _resolve_pool(components, _product_pool(target), id, label)
    target isa CoupledProduct || return primary
    if !isnothing(target.divert_to)
        name = target.divert_to
        hasproperty(components, name) ||
            throw(ArgumentError("process :$id references unknown coupled pool :$name"))
        pool = _resolve_pool(components, name, id, label)
        _validate_element(element(pool), element(primary), id, label)
    end
    _validate_coupled_pools(components, target, id)
    for coupling in values(target.couplings)
        _validate_coupled_pools(components, coupling, id)
    end
    return primary
end

function _canonical_target_elements(target::ProductTarget, reference_element::Symbol)
    return NamedTuple{(reference_element,)}((target,))
end
_canonical_target_elements(target::NamedTuple, _) = target

function _canonical_product_targets(id, products, components, reference_element, label)
    isnothing(reference_element) &&
        any(destination -> destination isa ProductTarget, values(products.destinations)) &&
        throw(
            ArgumentError(
                "process :$id $label uses scalar product destinations but its reference state has no element",
            ),
        )
    names = keys(products.destinations)
    targets = NamedTuple{names}(
        Tuple(
            _canonical_target_elements(
                getproperty(products.destinations, name), reference_element
            ) for name in names
        ),
    )

    for (name, elements) in pairs(targets), (target_element, target) in pairs(elements)
        pool = _resolve_product_pool(components, target, id, "$label product :$name target")
        _validate_element(
            element(pool), target_element, id, "$label product :$name target :$target"
        )
    end
    return targets
end

"""Resolve represented elemental inventories to states and optional composition parameters."""
function _material_sources(components, name::Symbol, id::Symbol, label::AbstractString)
    plankton = _plankton_component(components, name, id, label)
    explicit = _plankton_element_states(components, name, id, label)
    implicit = composition(plankton)
    names = Tuple(sort!(collect((keys(explicit)..., keys(implicit)...)); by=String))
    reference = PlanktonStateRef(name, reference_state(plankton))
    return NamedTuple{names}(
        Tuple(
            hasproperty(explicit, element) ? getproperty(explicit, element) : reference for
            element in names
        ),
    )
end

function _check_product_elements(id, targets, represented, label)
    actual = Set(keys(first(values(targets))))
    expected = Set(represented)
    actual == expected || throw(
        ArgumentError(
            "process :$id $label product elements $actual must match represented elements $expected",
        ),
    )
    return nothing
end

"""Elements represented by any participant; products route only each participant's inventory."""
function _represented_elements(sources::NamedTuple)
    return Tuple(
        sort!(
            unique([
                element for inventory in values(sources) for element in keys(inventory)
            ]);
            by=String,
        ),
    )
end

"""Attach setup-validated semantic facts to a process before compilation.

Custom process implementations may extend this hook when lowering needs setup-resolved facts
beyond the authored process object.
"""
process_facts(::AbstractProcess, ::Symbol, ::NamedTuple) = NamedTuple()

# Resolve the response once, in the same canonical order used for factor compilation.
function _growth_source_paths(id, resources, factors, paths=(;), path=())
    for (i, factor) in enumerate(values(factors))
        if factor isa MultiSourceFactor
            isnothing(path) && throw(
                ArgumentError(
                    "process :$id requires multi-source responses directly in Growth or NutrientLimitation",
                ),
            )
            pools = _source_pools(factor)
            target = findfirst(
                supply ->
                    supply isa Tuple &&
                    length(supply) == length(pools) &&
                    issetequal(supply, pools),
                resources,
            )
            isnothing(target) && throw(
                ArgumentError("process :$id must list $pools in additional_resources")
            )
            haskey(paths, target) && throw(
                ArgumentError("process :$id has multiple uptake responses for :$target")
            )
            # Source shares follow the response order, independent of the declared pool order.
            sources = Tuple(enumerate(pools))
            paths = (; paths..., target => (; path=(path..., i), sources))
            continue
        end
        nested = factor_subfactors(factor)
        isempty(nested) && continue
        # A custom composite may permit growth even when every source is exhausted.
        parent = path === () && factor isa NutrientLimitation ? (i,) : nothing
        paths = _growth_source_paths(id, resources, nested, paths, parent)
    end
    return paths
end

function process_facts(process::Growth, id::Symbol, components::NamedTuple)
    plankton_states = Tuple(
        _resolve_reference_state(components, plankton, id, "plankton") for
        plankton in process.plankton
    )
    reference_element = _state_element(components, first(plankton_states))
    isnothing(reference_element) && throw(
        ArgumentError("process :$id growth reference state must represent an Element")
    )
    _validate_state_elements(
        components, plankton_states, reference_element, id, "plankton reference state"
    )

    reference_resource = _resolve_pool(
        components, process.reference_resource, id, "growth reference resource"
    )
    _validate_element(
        element(reference_resource),
        reference_element,
        id,
        "growth reference resource :$(process.reference_resource)",
    )

    if !isnothing(process.rate_limit)
        _resolve_pool(components, process.rate_limit.resource, id, "growth rate limit")
    end

    light = formulation(process)
    if light isa Photoacclimation
        for name in process.plankton
            pigment = _resolve_plankton_state(
                components, name, light.chlorophyll_state, id, "photoacclimation"
            )
            isnothing(_state_element(components, pigment)) || throw(
                ArgumentError(
                    "process :$id chlorophyll state :$name.$(pigment.state) must be non-elemental",
                ),
            )
        end
    end

    required = Set(keys(process.additional_resources))
    implicit = Set{Symbol}()
    for plankton_name in process.plankton
        union!(implicit, keys(composition(getproperty(components, plankton_name))))
    end
    required == implicit || throw(
        ArgumentError(
            "process :$id growth additional_resources $required must match " *
            "implicit composition elements $implicit across participating plankton",
        ),
    )
    source_paths = _growth_source_paths(id, process.additional_resources, process.factors)
    withdrawals = (;)
    for (target_element, supply) in pairs(process.additional_resources)
        if supply isa Tuple && !haskey(source_paths, target_element)
            throw(
                ArgumentError(
                    "process :$id needs a multi-source response for :$target_element"
                ),
            )
        end
        pools = _resource_pools(supply)
        isempty(pools) && continue
        withdrawal = get(source_paths, target_element, supply)
        withdrawals = (; withdrawals..., target_element => withdrawal)
        for resource_name in pools
            resource = _resolve_pool(
                components, resource_name, id, "growth additional resource :$target_element"
            )
            _validate_element(
                element(resource),
                target_element,
                id,
                "growth additional resource :$target_element component :$resource_name",
            )
        end
    end

    product_targets = if isnothing(process.products)
        nothing
    else
        targets = _canonical_product_targets(
            id, process.products, components, reference_element, "growth products"
        )
        _check_product_elements(
            id,
            targets,
            (reference_element, keys(process.additional_resources)...),
            "growth products",
        )
        targets
    end

    return (; plankton_states, reference_element, product_targets, withdrawals)
end

function process_facts(process::NutrientUptake, id::Symbol, components::NamedTuple)
    target = _resolve_plankton_state(
        components, process.plankton, process.target_state, id, "uptake target"
    )
    reference = _resolve_reference_state(
        components, process.plankton, id, "uptake reference"
    )
    target.state === reference.state && throw(
        ArgumentError(
            "process :$id nutrient uptake target and reference states must be distinct"
        ),
    )
    resource = _resolve_pool(components, process.resource, id, "nutrient uptake resource")
    _validate_element(
        element(resource),
        _state_element(components, target),
        id,
        "nutrient uptake resource :$(process.resource)",
    )
    return (; target, reference, resource=process.resource)
end

function process_facts(process::Consumption, id::Symbol, components::NamedTuple)
    consumer_states = Tuple(
        _resolve_reference_state(components, consumer, id, "consumer") for
        consumer in process.consumers
    )
    reference_element = _state_element(components, first(consumer_states))
    isnothing(reference_element) && throw(
        ArgumentError(
            "process :$id consumption requires an elemental consumer reference state"
        ),
    )
    _validate_state_elements(
        components, consumer_states, reference_element, id, "consumer reference state"
    )
    consumer_element_states = NamedTuple{process.consumers}(
        Tuple(
            _material_sources(components, consumer, id, "consumer") for
            consumer in process.consumers
        ),
    )

    if process.formulation isa GrazingFormulation
        resources = Tuple(
            _resolve_reference_state(components, resource, id, "living resource") for
            resource in process.resources
        )
        _validate_state_elements(
            components, resources, reference_element, id, "resource reference state"
        )
        resource_state_sets = NamedTuple{process.resources}(
            Tuple(
                _plankton_state_refs(components, resource, id, "living resource") for
                resource in process.resources
            ),
        )
        resource_element_states = NamedTuple{process.resources}(
            Tuple(
                _material_sources(components, resource, id, "living resource") for
                resource in process.resources
            ),
        )

        if process.assimilation_basis === :consumer
            for inventories in (resource_element_states, consumer_element_states),
                (name, materials) in pairs(inventories)

                allequal(values(materials)) || throw(
                    ArgumentError("process :$id requires fixed composition for :$name")
                )
            end
        else
            for (resource, source) in pairs(resource_element_states)
                for (consumer, destination) in pairs(consumer_element_states)
                    all(element -> hasproperty(destination, element), keys(source)) ||
                        throw(
                            ArgumentError(
                                "process :$id consumer :$consumer lacks an elemental state " *
                                "required to assimilate prey :$resource",
                            ),
                        )
                end
            end
        end

        product_targets = if isnothing(process.products)
            nothing
        else
            source_elements = _represented_elements(resource_element_states)
            targets = _canonical_product_targets(
                id,
                process.products,
                components,
                reference_element,
                "unassimilated products",
            )
            _check_product_elements(id, targets, source_elements, "unassimilated products")
            targets
        end
        return (;
            consumer_states,
            consumer_element_states,
            resources,
            resource_state_sets,
            resource_element_states,
            reference_element,
            product_targets,
        )
    end

    any(
        !isempty(composition(getproperty(components, consumer))) for
        consumer in process.consumers
    ) && throw(
        ArgumentError(
            "process :$id heterotrophic uptake requires elemental balancing transfers for " *
            "consumers with implicit composition",
        ),
    )
    resources = process.resources
    for resource in resources
        pool = getproperty(components, resource)
        pool isa Pool || throw(
            ArgumentError("process :$id heterotrophic resource :$resource must be a Pool"),
        )
        _validate_element(
            element(pool), reference_element, id, "heterotrophic resource :$resource"
        )
    end
    product_targets = if isnothing(process.products)
        nothing
    else
        targets = _canonical_product_targets(
            id,
            process.products,
            components,
            reference_element,
            "unassimilated products",
        )
        _check_product_elements(id, targets, (reference_element,), "unassimilated products")
        targets
    end
    return (;
        consumer_states,
        consumer_element_states,
        resources,
        resource_state_sets=NamedTuple(),
        resource_element_states=NamedTuple(),
        reference_element,
        product_targets,
    )
end

function process_facts(process::Mortality, id::Symbol, components::NamedTuple)
    plankton_states = Tuple(
        _resolve_reference_state(components, plankton, id, "mortality plankton") for
        plankton in process.plankton
    )
    state_sets = NamedTuple{process.plankton}(
        Tuple(
            _plankton_state_refs(components, plankton, id, "mortality plankton") for
            plankton in process.plankton
        ),
    )
    material_sources = NamedTuple{process.plankton}(
        Tuple(
            _material_sources(components, plankton, id, "mortality plankton") for
            plankton in process.plankton
        ),
    )
    product_targets = if isnothing(process.products)
        nothing
    else
        reference_element = _state_element(components, first(plankton_states))
        isnothing(reference_element) && throw(
            ArgumentError(
                "process :$id mortality products require an elemental reference state",
            ),
        )
        _validate_state_elements(
            components,
            plankton_states,
            reference_element,
            id,
            "mortality reference state",
        )
        source_elements = _represented_elements(material_sources)
        targets = _canonical_product_targets(
            id, process.products, components, reference_element, "mortality products"
        )
        _check_product_elements(id, targets, source_elements, "mortality products")
        targets
    end
    return (; plankton_states, state_sets, material_sources, product_targets)
end

function process_facts(process::Loss, id::Symbol, components::NamedTuple)
    for (role, names) in pairs(participants(process))
        _resolve_pool(components, only(names), id, "loss $role")
    end
    return NamedTuple()
end

function process_facts(process::Remineralization, id::Symbol, components::NamedTuple)
    destination = _resolve_product_pool(
        components, process.destination, id, "remineralization destination"
    )
    reference = element(destination)
    for source in process.sources
        pool = _resolve_pool(components, source, id, "remineralization source")
        _validate_element(element(pool), reference, id, "remineralization source :$source")
    end
    return NamedTuple()
end
