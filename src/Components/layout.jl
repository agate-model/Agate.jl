"""One authoritative setup-time realization of components, realized entities, and inputs.

`ModelLayout` owns physical tracer positions, logical component entities, plankton-state
tracers, entity diameters, and final tracer/auxiliary input positions. Parameter-specific axes
are realized later by `ParameterPlan`.
"""
struct ModelLayout{
    ScalarType<:Real,
    TracerOrder,
    InputIndices,
    ComponentEntities,
    ComponentStateTracers,
    ComponentTracers,
    ComponentDiameters,
    SizeClasses,
    PFTIndices,
    SizeClassDiameters,
}
    scalar_type::Type{ScalarType}
    tracer_order::TracerOrder
    input_indices::InputIndices
    component_entities::ComponentEntities
    component_state_tracers::ComponentStateTracers
    component_tracers::ComponentTracers
    component_diameters::ComponentDiameters
    size_classes::SizeClasses
    pft_indices::PFTIndices
    size_class_diameters::SizeClassDiameters
end

function _plankton_names(components::NamedTuple)
    return Tuple(
        name for name in keys(components) if getproperty(components, name) isa Plankton
    )
end
function _pool_names(components::NamedTuple)
    return Tuple(
        name for name in keys(components) if getproperty(components, name) isa Pool
    )
end

@inline function _plankton_state_tracer(size_class::Symbol, state::Symbol, nstates::Int)
    return nstates == 1 ? size_class : Symbol(string(size_class), "_", state)
end

function _component_value(layout::ModelLayout, field::Symbol, component::Symbol)
    values = getfield(layout, field)
    hasproperty(values, component) || throw(ArgumentError("unknown component :$component"))
    return getproperty(values, component)
end

"""Return realized entity identities for one logical component."""
function component_entities(layout::ModelLayout, component::Symbol)
    return _component_value(layout, :component_entities, component)
end

"""Return the state-to-tracer mapping for a plankton, or `nothing` for a pool."""
function component_state_tracers(layout::ModelLayout, component::Symbol)
    return _component_value(layout, :component_state_tracers, component)
end

"""Return flattened concrete tracer identities realized by one logical component."""
function component_tracers(layout::ModelLayout, component::Symbol)
    return _component_value(layout, :component_tracers, component)
end

"""Return concrete tracers for one plankton state."""
function state_tracers(layout::ModelLayout, component::Symbol, state::Symbol)
    mapping = component_state_tracers(layout, component)
    mapping isa NamedTuple ||
        throw(ArgumentError("component :$component does not expose plankton states"))
    hasproperty(mapping, state) ||
        throw(ArgumentError("component :$component has no realized state :$state"))
    return getproperty(mapping, state)
end

function state_tracers(layout::ModelLayout, reference::PlanktonStateRef)
    return state_tracers(layout, reference.plankton, reference.state)
end

"""Return one concrete tracer for a plankton state and local realized-entity index."""
function state_tracer(
    layout::ModelLayout, reference::PlanktonStateRef, entity_index::Integer
)
    tracers = state_tracers(layout, reference)
    1 <= entity_index <= length(tracers) || throw(
        ArgumentError(
            "entity index $entity_index is out of bounds for plankton :$(reference.plankton) state :$(reference.state)",
        ),
    )
    return tracers[Int(entity_index)]
end

"""Return one diameter per population, with `nothing` for each unsized population.

Returns an empty tuple for an empty plankton group, or `nothing` for a material pool.
"""
function component_diameters(layout::ModelLayout, component::Symbol)
    return _component_value(layout, :component_diameters, component)
end

struct PopulationCount
    n::Int
    PopulationCount(n) = new(_population_count(n))
end

_canonicalize_pft_size(spec::PopulationCount, path) = spec
_canonicalize_pft_size(spec::NamedTuple{(:count,)}, path) = PopulationCount(spec.count)
realize_diameters(::Type{T}, spec::PopulationCount) where {T<:Real} = fill(nothing, spec.n)

function _canonicalize_pft_size(structure, path)
    structure === nothing && throw(
        ArgumentError(
            "$path is unspecified; give explicit diameters (e.g. [4.0]) or use 0 to omit the PFT",
        ),
    )
    return canonicalize_diameters(structure; path).specification
end

# `0` removes a group or PFT; a missing key inherits the corresponding default.
_is_zero_pft(value) = value isa Integer && !(value isa Bool) && iszero(value)

function _component_pft_defaults(components, defaults, plankton)
    hasproperty(defaults, plankton) && return getproperty(defaults, plankton)
    component = getproperty(components, plankton)
    structure = if isnothing(component.count)
        size_structure(component)
    else
        PopulationCount(component.count)
    end
    isnothing(structure) && return nothing
    return _is_zero_pft(structure) ? (;) : NamedTuple{(plankton,)}((structure,))
end

function has_default_pft(components, defaults, pft)
    return any(_plankton_names(components)) do plankton
        groups = _component_pft_defaults(components, defaults, plankton)
        return groups isa NamedTuple && hasproperty(groups, pft)
    end
end

"""Resolve PFT overrides against named family defaults or intrinsic component sizes.

A complete realization (as captured in recipes) is validated without re-inheriting defaults.
"""
function canonicalize_plankton_realization(
    components::NamedTuple, plankton_pfts=nothing; defaults=(;), complete::Bool=false
)
    plankton_names = _plankton_names(components)
    if !isnothing(plankton_pfts)
        plankton_pfts isa NamedTuple ||
            throw(ArgumentError("plankton_pfts must be a NamedTuple"))
        all(name -> name in plankton_names, keys(plankton_pfts)) || throw(
            ArgumentError(
                "plankton_pfts has unknown plankton components; expected $(plankton_names)",
            ),
        )
    end
    defaults isa NamedTuple ||
        throw(ArgumentError("default_plankton_pfts must return a NamedTuple"))
    all(name -> name in plankton_names, keys(defaults)) ||
        throw(ArgumentError("default_plankton_pfts has unknown plankton components"))

    assigned = Set{Symbol}()
    values = ntuple(length(plankton_names)) do i
        plankton = plankton_names[i]
        provided = !isnothing(plankton_pfts) && hasproperty(plankton_pfts, plankton)
        authored = provided ? getproperty(plankton_pfts, plankton) : nothing
        named_default = hasproperty(defaults, plankton)
        base = _component_pft_defaults(components, defaults, plankton)
        _is_zero_pft(base) && (base = (;))
        if complete
            provided || throw(ArgumentError("complete plankton_pfts is missing :$plankton"))
            pfts_input = authored
        elseif !provided
            isnothing(base) && throw(
                ArgumentError(
                    "component :$plankton has an unspecified size structure; " *
                    "supply a count or diameters through `plankton_pfts` or use $plankton=0 to omit it",
                ),
            )
            pfts_input = base
        elseif _is_zero_pft(authored)
            pfts_input = (;)
        elseif authored isa NamedTuple
            if isempty(authored)
                pfts_input = isnothing(base) ? (;) : base
            elseif named_default
                base isa NamedTuple || throw(
                    ArgumentError("default_plankton_pfts.$plankton must be a NamedTuple"),
                )
                pfts_input = merge(base, authored)
            else
                # New named PFTs replace the intrinsic, unnamed component default.
                pfts_input = authored
            end
        else
            throw(ArgumentError("plankton component :$plankton must be a NamedTuple or 0"))
        end
        pfts_input isa NamedTuple || throw(
            ArgumentError(
                "plankton component :$plankton PFT realization must be a NamedTuple"
            ),
        )

        # Canonical identity order is independent of authored key order.
        pfts = Tuple(
            sort!(
                Symbol[pft for (pft, spec) in pairs(pfts_input) if !_is_zero_pft(spec)];
                by=String,
            ),
        )
        specifications = ntuple(length(pfts)) do j
            pft = pfts[j]
            pft in assigned &&
                throw(ArgumentError("plankton PFT :$pft is assigned more than once"))
            push!(assigned, pft)
            return _canonicalize_pft_size(
                getproperty(pfts_input, pft), "plankton PFT :$pft size_structure"
            )
        end
        return NamedTuple{pfts}(specifications)
    end
    return NamedTuple{plankton_names}(values)
end

function _input_indices(tracer_order::Tuple, auxiliary_fields::Tuple)
    all(field -> field isa Symbol, auxiliary_fields) ||
        throw(ArgumentError("auxiliary_fields entries must be Symbols"))
    length(unique(auxiliary_fields)) == length(auxiliary_fields) ||
        throw(ArgumentError("auxiliary_fields contains duplicate entries"))
    conflicts = Tuple(field for field in auxiliary_fields if field in tracer_order)
    isempty(conflicts) || throw(
        ArgumentError("auxiliary fields conflict with tracer names: $(collect(conflicts))"),
    )
    input_names = (tracer_order..., auxiliary_fields...)
    return NamedTuple{input_names}(Tuple(eachindex(input_names)))
end

function with_auxiliary_fields(layout::ModelLayout, auxiliary_fields::Tuple)
    return ModelLayout(
        layout.scalar_type,
        layout.tracer_order,
        _input_indices(layout.tracer_order, auxiliary_fields),
        layout.component_entities,
        layout.component_state_tracers,
        layout.component_tracers,
        layout.component_diameters,
        layout.size_classes,
        layout.pft_indices,
        layout.size_class_diameters,
    )
end

function _check_new_identities!(
    name::Symbol, entities, tracers, prior_entities::Set{Symbol}, prior_tracers::Set{Symbol}
)
    conflicts = Symbol[]
    for entity in entities
        (entity in prior_entities || entity in prior_tracers) && push!(conflicts, entity)
    end
    for tracer in tracers
        (tracer in prior_entities || tracer in prior_tracers) && push!(conflicts, tracer)
    end
    isempty(conflicts) || throw(
        ArgumentError(
            "component/PFT :$name realizes duplicate entity/tracer identities $(unique(conflicts))",
        ),
    )
    union!(prior_entities, entities)
    union!(prior_tracers, tracers)
    return nothing
end

"""Realize canonical plankton/PFT inputs; empty logical plankton groups contribute no tracers."""
function realize_model_layout(
    components::NamedTuple,
    plankton_pfts::NamedTuple;
    scalar_type::Type{T}=Float64,
    auxiliary_fields::Tuple=(),
) where {T<:Real}
    all(component -> component isa Union{Plankton,Pool}, values(components)) ||
        throw(ArgumentError("all model components must be Plankton or Pool values"))

    component_names = keys(components)
    plankton_names = _plankton_names(components)
    pool_names = _pool_names(components)

    entities_by_component = Dict{Symbol,Vector{Symbol}}(
        name => Symbol[] for name in component_names
    )
    tracers_by_component = Dict{Symbol,Vector{Symbol}}(
        name => Symbol[] for name in component_names
    )
    diameters_by_component = Dict{Symbol,Any}(name => nothing for name in component_names)
    state_tracers_by_component = Dict{Symbol,Any}(
        name => nothing for name in component_names
    )

    state_tracer_vectors = Dict{Symbol,Dict{Symbol,Vector{Symbol}}}()

    tracer_order = Symbol[]
    seen_entities = Set{Symbol}()
    seen_tracers = Set{Symbol}()

    # Physical pools are always appended before plankton states.
    for name in pool_names
        entities = (name,)
        _check_new_identities!(name, entities, entities, seen_entities, seen_tracers)
        push!(entities_by_component[name], name)
        push!(tracer_order, name)
        push!(tracers_by_component[name], name)
    end

    for plankton in plankton_names
        state_names = states(getproperty(components, plankton))
        state_tracer_vectors[plankton] = Dict(state => Symbol[] for state in state_names)
        pfts = getproperty(plankton_pfts, plankton)
        diameters_by_component[plankton] = Union{Nothing,T}[]
    end

    size_classes = Symbol[]
    size_class_diameters = Union{Nothing,T}[]
    pft_names = Tuple(
        pft for plankton in plankton_names for
        pft in keys(getproperty(plankton_pfts, plankton))
    )
    pft_index_values = Vector{Any}(undef, length(pft_names))
    pft_position = 0

    for plankton in plankton_names
        component = getproperty(components, plankton)
        for (pft, specification) in pairs(getproperty(plankton_pfts, plankton))
            pft_position += 1
            realized_diameters = realize_diameters(T, specification)
            realized_size_classes = ntuple(
                i -> Symbol(string(pft), "_", i), length(realized_diameters)
            )
            state_names = states(component)
            nstates = length(state_names)
            pft_global_indices = Int[]

            for pft_local in eachindex(realized_size_classes)
                size_class = realized_size_classes[pft_local]
                physical_tracers = Tuple(
                    _plankton_state_tracer(size_class, state, nstates) for
                    state in state_names
                )
                _check_new_identities!(
                    pft, (size_class,), physical_tracers, seen_entities, seen_tracers
                )

                push!(size_classes, size_class)
                push!(size_class_diameters, realized_diameters[pft_local])
                global_size_class_index = length(size_classes)
                push!(pft_global_indices, global_size_class_index)
                push!(entities_by_component[plankton], size_class)
                push!(diameters_by_component[plankton], realized_diameters[pft_local])

                for (state_position, state) in pairs(state_names)
                    tracer = physical_tracers[state_position]
                    push!(tracer_order, tracer)
                    push!(tracers_by_component[plankton], tracer)
                    push!(state_tracer_vectors[plankton][state], tracer)
                end
            end
            pft_index_values[pft_position] = Tuple(pft_global_indices)
        end
    end

    pft_indices = NamedTuple{pft_names}(Tuple(pft_index_values))

    for plankton in plankton_names
        component = getproperty(components, plankton)
        state_names = states(component)
        state_tracers_by_component[plankton] = NamedTuple{state_names}(
            Tuple(Tuple(state_tracer_vectors[plankton][state]) for state in state_names)
        )
        diameters_by_component[plankton] = Tuple(diameters_by_component[plankton])
    end

    component_entities_values = NamedTuple{component_names}(
        Tuple(Tuple(entities_by_component[name]) for name in component_names)
    )
    component_state_tracers_values = NamedTuple{component_names}(
        Tuple(state_tracers_by_component[name] for name in component_names)
    )
    component_tracers_values = NamedTuple{component_names}(
        Tuple(Tuple(tracers_by_component[name]) for name in component_names)
    )
    component_diameters_values = NamedTuple{component_names}(
        Tuple(diameters_by_component[name] for name in component_names)
    )

    tracer_order_tuple = Tuple(tracer_order)
    return ModelLayout(
        T,
        tracer_order_tuple,
        _input_indices(tracer_order_tuple, auxiliary_fields),
        component_entities_values,
        component_state_tracers_values,
        component_tracers_values,
        component_diameters_values,
        Tuple(size_classes),
        pft_indices,
        Tuple(size_class_diameters),
    )
end

"""Canonicalize authored plankton realization inputs and realize one `ModelLayout`."""
function realize_model_layout(
    components::NamedTuple;
    scalar_type::Type{T}=Float64,
    plankton_pfts=nothing,
    plankton_defaults=(;),
    plankton_pfts_complete::Bool=false,
    auxiliary_fields::Tuple=(),
) where {T<:Real}
    pfts = canonicalize_plankton_realization(
        components,
        plankton_pfts;
        defaults=plankton_defaults,
        complete=plankton_pfts_complete,
    )
    return realize_model_layout(components, pfts; scalar_type=T, auxiliary_fields)
end

"""Return compact host-side metadata derived from one authoritative `ModelLayout`."""
function model_metadata(layout::ModelLayout; parameter_axes=(;), parameter_constraints=())
    pft_names = keys(layout.pft_indices)
    pft_entities = NamedTuple{pft_names}(
        ntuple(length(pft_names)) do i
            indices = getproperty(layout.pft_indices, pft_names[i])
            return Tuple(layout.size_classes[index] for index in indices)
        end,
    )
    plankton_tracer_set = Set{Symbol}()
    class_tracers = Dict{Symbol,Tuple}()
    for (name, mapping) in pairs(layout.component_state_tracers)
        mapping isa NamedTuple || continue
        union!(plankton_tracer_set, component_tracers(layout, name))
        for (i, entity) in enumerate(component_entities(layout, name))
            class_tracers[entity] = map(tracers -> tracers[i], values(mapping))
        end
    end
    pft_tracers = map(pft_entities) do entities
        return Tuple(tracer for entity in entities for tracer in class_tracers[entity])
    end
    size_class_tracers = NamedTuple{layout.size_classes}(
        Tuple(class_tracers[entity] for entity in layout.size_classes)
    )
    diagnostic_groups = (size_class_tracers, pft_tracers, layout.component_tracers)
    plankton_tracers = Tuple(
        tracer for tracer in layout.tracer_order if tracer in plankton_tracer_set
    )
    return (;
        pft_entities,
        layout.component_entities,
        component_tracers=layout.component_tracers,
        diagnostic_groups,
        plankton_tracers,
        plankton_diameters=layout.size_class_diameters,
        parameter_axes,
        parameter_constraints,
    )
end
