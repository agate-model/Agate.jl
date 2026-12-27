"""Validated process instance in canonical model state.

`semantic_facts` contains setup-only scientific decisions that compilation may trust. `binding_refs`
contains dense references into the canonical model's ordered parameter-binding vector, arranged
alongside the process/factor/product structure so lowering never reconstructs scientific paths.
"""
struct CanonicalProcess{Process<:AbstractProcess,SemanticFacts,BindingRefs}
    id::Symbol
    process::Process
    semantic_facts::SemanticFacts
    binding_refs::BindingRefs
end

function CanonicalProcess(id::Symbol, process::Process) where {Process<:AbstractProcess}
    return CanonicalProcess(id, process, NamedTuple(), NamedTuple())
end
function CanonicalProcess(
    id::Symbol, process::Process, semantic_facts::SemanticFacts
) where {Process<:AbstractProcess,SemanticFacts}
    return CanonicalProcess(id, process, semantic_facts, NamedTuple())
end

"""Return the stable identity of a canonical process."""
process_id(process::CanonicalProcess) = process.id
formulation(process::CanonicalProcess) = formulation(process.process)
factors(process::CanonicalProcess) = factors(process.process)
participants(process::CanonicalProcess) = participants(process.process)

# Dense parameter-binding reference collection

function _resolve_requirement_qualifier(
    requirement::ParameterRequirement, context::NamedTuple
)
    isnothing(requirement.qualify) && return nothing
    hasproperty(context, requirement.qualify) || return nothing
    value = getproperty(context, requirement.qualify)
    value isa Symbol || throw(
        ArgumentError(
            "parameter requirement qualifier :$(requirement.qualify) must identify one Symbol",
        ),
    )
    return Qualifier(requirement.qualify, value)
end

function _binding_axis_components(named::CanonicalProcess, axes::Tuple, qualifier)
    process_participants = participants(named)
    return map(axes) do axis
        qualifier isa Qualifier && qualifier.axis === axis && return (qualifier.value,)
        hasproperty(process_participants, axis) || throw(
            ArgumentError(
                "parameter applicability axis :$axis is not a participant role of process :$(process_id(named))",
            ),
        )
        return getproperty(process_participants, axis)
    end
end

function _parameter_use_metadata(
    named::CanonicalProcess, path::Tuple, requirement::ParameterRequirement, qualifier
)
    return (;
        process=process_id(named),
        path,
        requirement_name=requirement.name,
        qualifier,
        axes=requirement.axes,
        domain=requirement.domain,
        axis_components=_binding_axis_components(named, requirement.axes, qualifier),
    )
end

function _append_parameter_uses!(
    uses::Vector{Any},
    seen::Set{Any},
    named::CanonicalProcess,
    path::Tuple,
    node;
    context::NamedTuple=NamedTuple(),
    requirements=parameter_requirements(node),
)
    names = Tuple(requirement.name for requirement in requirements)
    bindings = _resolve_authored_bindings(node, requirements)
    refs = Vector{Int}(undef, length(requirements))
    for i in eachindex(requirements)
        requirement = requirements[i]
        qualifier = _resolve_requirement_qualifier(requirement, context)
        metadata = _parameter_use_metadata(named, path, requirement, qualifier)
        qualifier_key = isnothing(qualifier) ? nothing : (qualifier.axis, qualifier.value)
        identity = (
            metadata.process, metadata.path, metadata.requirement_name, qualifier_key
        )
        identity in seen && throw(
            ArgumentError(
                "canonical processes declare duplicate parameter binding key $identity"
            ),
        )
        push!(seen, identity)
        parameter, explicit, binding_qualifiers = _resolve_binding_target(
            bindings, requirement, qualifier
        )
        push!(uses, (; metadata..., parameter, explicit, binding_qualifiers))
        refs[i] = length(uses)
    end
    return NamedTuple{names}(Tuple(refs))
end

function _collect_factor_binding_refs!(
    uses::Vector{Any},
    seen::Set{Any},
    named::CanonicalProcess,
    path::Tuple,
    factor::AbstractFactor,
)
    binding_refs = _append_parameter_uses!(uses, seen, named, path, factor)
    subfactors = _resolve_factor_subfactors(factor)
    names = keys(subfactors)
    subfactor_refs = NamedTuple{names}(
        Tuple(
            _collect_factor_binding_refs!(
                uses, seen, named, factor_subfactor_path(path, factor, name), subfactor
            ) for (name, subfactor) in pairs(subfactors)
        ),
    )
    return (; parameters=binding_refs, subfactors=subfactor_refs)
end

# Resolve the ordered ratio references once, before a process expands into
# size classes or feeding links. Only the weights enter the runtime equations.
function _collect_coupling_refs!(uses, seen, named, path, coupling, route_factors)
    refs = _append_parameter_uses!(uses, seen, named, path, coupling)
    first_factor = length(route_factors) + 1
    for (name, factor) in pairs(factors(coupling))
        push!(route_factors, (; path=(path..., :factors, name), factor))
    end
    factor_indices = first_factor:length(route_factors)
    routes = NamedTuple[]
    for (sign, targets) in ((1, coupling.gains), (-1, coupling.losses)),
        (pool, ratio) in pairs(targets)

        ratios = map(_ratio_bindings(pool, ratio)) do (key, _)
            return refs[key]
        end
        push!(routes, (; pool, sign, ratios))
    end
    groups = NamedTuple[]
    if coupling isa CoupledProduct
        for (name, group) in pairs(coupling.couplings)
            group_path = (path..., :couplings, name)
            push!(
                groups,
                _collect_coupling_refs!(
                    uses, seen, named, group_path, group, route_factors
                ),
            )
        end
    end
    return (; fraction=get(refs, :fraction, nothing), factor_indices, routes, groups)
end

# Keep these separate from rate factors for source allocation and diagnostics.
_route_factors(named::CanonicalProcess) = get(named.binding_refs, :route_factors, ())

function _collect_product_binding_refs!(
    uses::Vector{Any},
    seen::Set{Any},
    named::CanonicalProcess,
    path::Tuple,
    products::Products,
    route_factors,
)
    if !isempty(products.fraction_axes) && !(named.process isa Mortality)
        throw(
            ArgumentError(
                "process :$(process_id(named)) only supports scalar product fractions"
            ),
        )
    end
    fraction_names = keys(products.fractions)
    fractions = NamedTuple{fraction_names}(
        Tuple(
            _append_parameter_uses!(
                uses,
                seen,
                named,
                path,
                products;
                context=(product=product,),
                requirements=(_product_fraction_requirement(products, product),),
            ) for product in fraction_names
        ),
    )

    targets = named.semantic_facts.product_targets
    couplings = map(keys(targets)) do product
        destinations = targets[product]
        refs = map(keys(destinations)) do element
            target = destinations[element]
            target isa CoupledProduct || return nothing
            return _collect_coupling_refs!(
                uses, seen, named, (path..., product, element), target, route_factors
            )
        end
        return NamedTuple{keys(destinations)}(refs)
    end
    return (; fractions, couplings=NamedTuple{keys(targets)}(couplings))
end

# Parameter groups follow logical participants, independently of storage axes.
_binding_role(::AbstractProcess) = nothing
_binding_role(::Mortality) = :plankton
_binding_role(::Remineralization) = :source

function _collect_process_binding_refs!(
    uses::Vector{Any}, seen::Set{Any}, named::CanonicalProcess, components
)
    @nospecialize components
    process = named.process
    role = _binding_role(process)
    process_refs = if isnothing(role)
        _append_parameter_uses!(uses, seen, named, (), process)
    else
        names = getproperty(participants(named), role)
        NamedTuple{names}(
            Tuple(
                _append_parameter_uses!(
                    uses, seen, named, (), process; context=NamedTuple{(role,)}((name,))
                ) for name in names
            ),
        )
    end

    process_factors = factors(process)
    factor_names = keys(process_factors)
    factor_refs = NamedTuple{factor_names}(
        Tuple(
            _collect_factor_binding_refs!(uses, seen, named, (:factors, name), factor) for
            (name, factor) in pairs(process_factors)
        ),
    )

    route_factors = NamedTuple[]
    products = process_products(process)
    product_refs = if process isa Remineralization && process.destination isa CoupledProduct
        _collect_coupling_refs!(
            uses, seen, named, (:destination,), process.destination, route_factors
        )
    elseif isnothing(products)
        nothing
    else
        _collect_product_binding_refs!(
            uses, seen, named, product_path(process), products, route_factors
        )
    end

    refs = (; process=process_refs, factors=factor_refs, products=product_refs)
    couplings = _flux_couplings(process)
    if !isempty(couplings)
        coupling_refs = map(keys(couplings)) do source
            return _collect_coupling_refs!(
                uses, seen, named, (:couplings, source), couplings[source], route_factors
            )
        end
        refs = (; refs..., couplings=NamedTuple{keys(couplings)}(coupling_refs))
    end
    if !isempty(route_factors)
        for (i, entry) in pairs(route_factors)
            (; path, factor) = entry
            _validate_factor_for_process(named.id, process, factor, components, path)
            bindings = _collect_factor_binding_refs!(uses, seen, named, path, factor)
            route_factors[i] = (; path, factor, bindings)
        end
        refs = (; refs..., route_factors)
    end
    if process isa Growth && !isnothing(process.rate_limit)
        rate_limit = _append_parameter_uses!(
            uses, seen, named, (:rate_limit,), process.rate_limit
        )
        return (; refs..., rate_limit)
    end
    return refs
end
