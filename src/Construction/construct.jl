using OceanBioME: BoxModelGrid, setup_velocity_fields

using Adapt: adapt

import Oceananigans

using Oceananigans.Architectures: architecture, child_architecture, CPU, GPU

using ..ModelFamilies:
    AbstractModelFamily,
    component_definitions,
    default_plankton_pfts,
    plankton_roles,
    select_variant

using ..Components: realize_model_layout, with_auxiliary_fields, model_metadata

import ..Processes

using ..Processes:
    ModelDefinition,
    canonicalize_model,
    driver_identities,
    build_parameter_plan,
    parameter_plan_metadata

using ..Compilation: CompileContext, compile_model_tendencies, model_rate_specs_by_process

"""Move `x` to the requested Oceananigans architecture."""
function on_architecture(arch, x)
    arch === nothing && return x
    arch isa CPU && return x

    return adapt(architecture_array_type(arch), x)
end

function on_architecture(
    arch, bgc::AgateBGC{Parameters,Equations,SinkingVelocities,Metadata,AuxiliaryFields}
) where {Parameters,Equations,SinkingVelocities,Metadata,AuxiliaryFields}
    arch === nothing && return bgc
    arch isa CPU && return bgc

    to = architecture_array_type(arch)
    # Move runtime storage while retaining metadata on the host-side object.
    return AgateBGC(
        adapt(to, bgc.parameters),
        adapt(to, bgc.equations),
        AuxiliaryFields,
        adapt(to, bgc.sinking_velocities),
        bgc.metadata,
    )
end

"""Return the preferred array storage type for `arch`."""
function architecture_array_type(arch)
    local_arch = child_architecture(arch)
    local_arch isa CPU && return Array
    local_arch isa GPU && return Oceananigans.Architectures.array_type(local_arch)
    return Array
end

"""Resolve the scalar type from an explicit choice, the grid, or `Float64`."""
function resolve_construction_scalar_type(grid, scalar_type)
    if scalar_type !== nothing
        scalar_type isa Type || throw(
            ArgumentError(
                "scalar_type must be a concrete subtype of Real; got $(scalar_type)"
            ),
        )
        scalar_type <: Real || throw(
            ArgumentError(
                "scalar_type must be a concrete subtype of Real; got $(scalar_type)"
            ),
        )
        isconcretetype(scalar_type) ||
            throw(ArgumentError("scalar_type must be concrete; got $(scalar_type)"))
        return scalar_type
    end

    grid !== nothing && return eltype(grid)
    return Float64
end

convert_sinking_tracers(::Type{T}, ::Nothing) where {T<:Real} = nothing
function convert_sinking_tracers(::Type{T}, sinking_tracers::NamedTuple) where {T<:Real}
    names = Tuple(sort!(collect(keys(sinking_tracers)); by=String))
    return NamedTuple{names}(
        Tuple(convert(T, getproperty(sinking_tracers, name)) for name in names)
    )
end

function validate_sinking_tracers(sinking_tracers, layout)
    isnothing(sinking_tracers) && return nothing
    sinking_tracers isa NamedTuple || throw(
        ArgumentError(
            "sinking_tracers must be a NamedTuple mapping realized tracer names to nonnegative finite speeds.",
        ),
    )

    realized = Set(layout.tracer_order)
    for (tracer, speed) in pairs(sinking_tracers)
        tracer in realized || throw(
            ArgumentError(
                "Unknown sinking tracer :$tracer; expected a realized tracer in $(layout.tracer_order).",
            ),
        )
        speed isa Real && !(speed isa Bool) || throw(
            ArgumentError(
                "Sinking speed for :$tracer must be a real number; got $(repr(speed))."
            ),
        )
        isfinite(speed) || throw(
            ArgumentError("Sinking speed for :$tracer must be finite; got $(repr(speed))."),
        )
        speed >= zero(speed) || throw(
            ArgumentError(
                "Sinking speed for :$tracer must be nonnegative; got $(repr(speed))."
            ),
        )
    end
    return nothing
end

"""Map user-facing plankton role overrides into logical component names.

Omitted roles inherit the family's defaults; group `0` removes that role.
The generic construction path applies defaults and validates diameter specifications.
"""
function plankton_realization(
    family::AbstractModelFamily, size_structure; variant::Symbol=:default
)
    family = _selected_family(family, variant)
    size_structure isa NamedTuple ||
        throw(ArgumentError("size_structure must be a NamedTuple"))
    roles = plankton_roles(family)
    all(role -> role in keys(roles), keys(size_structure)) ||
        throw(ArgumentError("size_structure has unknown roles; expected $(keys(roles))"))
    names = Tuple(getproperty(roles, role) for role in keys(size_structure))
    return NamedTuple{names}(values(size_structure))
end

function _active_drivers(canonical, rates)
    drivers = driver_identities(canonical)
    isempty(drivers) && return drivers
    active = Tuple(entry.name for entry in rates if !isempty(entry.rate_specs))
    length(active) == length(rates) && return drivers
    return Processes._canonical_driver_identities(NamedTuple{active}(canonical.processes))
end

function _construct_process_definition(
    definition::ModelDefinition;
    plankton_pfts=nothing,
    plankton_defaults=(;),
    plankton_pfts_complete::Bool=false,
    parameter_overrides::NamedTuple=(;),
    model_settings::NamedTuple=(;),
    diagnostic_provider=nothing,
    sinking_tracers=nothing,
    open_bottom::Bool=true,
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
    build_manifest::Bool=false,
    derivation_owner=nothing,
    manifest_family=nothing,
)
    if isnothing(grid) && !isnothing(sinking_tracers)
        grid = BoxModelGrid()
    end
    T = resolve_construction_scalar_type(grid, scalar_type)

    if !isnothing(grid)
        arch_grid = architecture(grid)
        if isnothing(arch)
            arch = arch_grid
        elseif typeof(arch) !== typeof(arch_grid)
            throw(
                ArgumentError(
                    "arch=$arch does not match architecture(grid)=$arch_grid. Architecture is determined by the grid.",
                ),
            )
        end
    else
        isnothing(arch) && (arch = CPU())
    end

    canonical = canonicalize_model(definition)
    isnothing(derivation_owner) && (derivation_owner = definition)
    isnothing(definition.parameter_definitions) &&
        !isempty(canonical.parameter_bindings) &&
        throw(
            ArgumentError(
                "construct(definition) requires ModelDefinition.parameter_definitions for the declared process parameter requirements.",
            ),
        )
    auxiliary_fields = driver_identities(canonical)
    layout = realize_model_layout(
        canonical.components;
        scalar_type=T,
        plankton_pfts,
        plankton_defaults,
        plankton_pfts_complete,
        auxiliary_fields,
    )
    parameter_plan = build_parameter_plan(canonical, layout)
    # Only fixed grazing needs resolved parameters before lowering.
    fixed = any(values(canonical.processes)) do named
        return named.process isa Processes.Consumption && named.process.fixed_links
    end
    prepare(layout) = _prepare_parameter_realization(
        canonical, layout, parameter_plan, parameter_overrides; derivation_owner
    )
    function prepare_links(layout)
        fixed || return nothing, nothing, ()
        realization = prepare(layout)
        omissions, checks = Processes.fixed_grazing_links(
            canonical, layout, parameter_plan, realization.values
        )
        return realization, omissions, checks
    end
    prepared, excluded, link_constraints = prepare_links(layout)
    # A declared factor needs its driver only when its process realizes rates.
    rate_specs_by_process = model_rate_specs_by_process(
        CompileContext(canonical, layout, parameter_plan, excluded)
    )
    required_drivers = _active_drivers(canonical, rate_specs_by_process)
    if required_drivers != auxiliary_fields
        # Pruning shifts input operands but leaves parameter axes intact.
        auxiliary_fields = required_drivers
        layout = with_auxiliary_fields(layout, auxiliary_fields)
        prepared, updated, link_constraints = prepare_links(layout)
        updated == excluded ||
            throw(ArgumentError("fixed grazing links cannot depend on pruned drivers"))
        rate_specs_by_process = model_rate_specs_by_process(
            CompileContext(canonical, layout, parameter_plan, excluded)
        )
    end
    validate_sinking_tracers(sinking_tracers, layout)
    sinking_tracers = convert_sinking_tracers(T, sinking_tracers)
    validate_sinking_tracers(sinking_tracers, layout)
    tracer_names = layout.tracer_order
    isnothing(prepared) && (prepared = prepare(layout))
    resolved_parameters = prepared.values
    constraints = if isempty(link_constraints)
        prepared.constraints
    else
        (link_constraints..., prepared.constraints...)
    end
    explicit_override_keys = prepared.explicit_override_keys

    runtime_parameters = runtime_parameter_values(parameter_plan, resolved_parameters)
    parameter_inputs = _parameter_input_metadata(prepared, parameter_overrides, arch)
    # A host-side constraint can also depend on unselected entries of device arrays.
    if !(arch isa CPU) && !isempty(constraints)
        parameter_inputs = (; parameter_inputs..., host_parameters=runtime_parameters)
    end
    equations = compile_model_tendencies(rate_specs_by_process; target_order=tracer_names)
    metadata = merge(
        model_metadata(
            layout;
            parameter_axes=parameter_plan_metadata(
                canonical, parameter_plan, keys(prepared.derivations)
            ),
            parameter_constraints=constraints,
        ),
        (; model_settings, rate_specs_by_process, diagnostic_provider, parameter_inputs),
    )
    sinking_velocities = if isnothing(sinking_tracers)
        nothing
    else
        setup_velocity_fields(sinking_tracers, grid, open_bottom)
    end
    bgc = AgateBGC(
        runtime_parameters, equations, auxiliary_fields, sinking_velocities, metadata
    )

    manifest = if build_manifest
        isnothing(manifest_family) && throw(
            ArgumentError("a model family is required to capture a replay manifest")
        )
        capture_model_manifest(
            manifest_family,
            resolved_parameters,
            model_settings,
            layout,
            parameter_plan;
            tracer_order=tracer_names,
            auxiliary_fields,
            explicit_override_keys,
            sinking_tracers,
            open_bottom,
            scalar_type=T,
        )
    else
        nothing
    end

    return on_architecture(arch, bgc), manifest
end

"""Choose a variant-specific provider without changing the recipe family identity."""
function _selected_family(family::AbstractModelFamily, variant::Symbol)
    selected = select_variant(family, Val(variant))
    selected isa AbstractModelFamily ||
        throw(ArgumentError("select_variant must return an AbstractModelFamily"))
    (selected === family || family_id(selected) == family_id(family)) ||
        throw(ArgumentError("selected variant must retain the model family_id"))
    return selected
end

function _construct_family_model(
    family::AbstractModelFamily,
    realization::NamedTuple;
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
    build_manifest::Bool=false,
    plankton_pfts_complete::Bool=false,
)
    T = resolve_construction_scalar_type(grid, scalar_type)
    model_settings = resolve_model_settings(family, realization.setting_overrides, T)
    process_realization = (;
        plankton_pfts=realization.plankton_pfts,
        parameter_overrides=realization.parameter_overrides,
        sinking_tracers=realization.sinking_tracers,
        open_bottom=realization.open_bottom,
    )
    return _construct_process_definition(
        ModelDefinition(family);
        process_realization...,
        plankton_defaults=default_plankton_pfts(family),
        plankton_pfts_complete,
        model_settings,
        grid,
        arch,
        scalar_type,
        build_manifest,
        derivation_owner=family,
        diagnostic_provider=family,
        manifest_family=family,
    )
end

function _construct_recipe(
    family::AbstractModelFamily,
    recipe::ModelRecipe;
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
    build_manifest::Bool=false,
)
    _check_recipe_family(family, recipe)
    selected = _selected_family(family, recipe.variant)
    realization = _family_realization(recipe)
    return _construct_family_model(
        selected,
        realization;
        grid,
        arch,
        scalar_type,
        build_manifest,
        plankton_pfts_complete=true,
    )
end

function _construct_family_model(
    family::AbstractModelFamily;
    plankton_pfts::NamedTuple=(;),
    variant::Symbol=:default,
    parameter_overrides::NamedTuple=(;),
    setting_overrides::NamedTuple=(;),
    sinking_tracers=nothing,
    open_bottom::Bool=true,
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
)
    realization = (;
        plankton_pfts, parameter_overrides, setting_overrides, sinking_tracers, open_bottom
    )
    selected = _selected_family(family, variant)
    return _construct_family_model(selected, realization; grid, arch, scalar_type)
end

"""
    construct(family::AbstractModelFamily;
              plankton_pfts=(;), variant=:default,
              parameter_overrides=(;), setting_overrides=(;),
              sinking_tracers=nothing, open_bottom=true, grid=nothing,
              arch=nothing, scalar_type=nothing) -> bgc

Construct a model family from its PFT overrides and scientific settings. Missing group and
PFT entries inherit family defaults; `0` removes a group or PFT. Resolved PFTs are
captured in recipes for deterministic replay. This is the supported construction seam for
external family packages after their own user-facing constructor syntax has been translated
into `plankton_pfts`, process parameter overrides, and family-level setting overrides. `variant` selects a provider
through `ModelFamilies.select_variant` before compilation. Runtime grid, architecture,
and scalar precision remain execution choices.
The family also supplies model-specific methods of `Agate.Diagnostics.diagnostic_terms`.
"""
function construct(family::AbstractModelFamily; kwargs...)
    bgc, _ = _construct_family_model(family; kwargs...)
    return bgc
end

function construct(family::AbstractModelFamily, variant::Symbol; kwargs...)
    return construct(family; variant, kwargs...)
end

"""
    construct(definition::ModelDefinition; kwargs...) -> bgc

Construct a model directly from authored components, named processes, and parameter
definitions. `plankton_pfts` optionally overrides logical plankton groups and their intrinsic
size structures: omitted groups use intrinsic defaults, and group `0` removes them.
Process participation determines interaction axes and required auxiliary drivers, and runtime
tracer equations are compiled during setup. `diagnostic_provider` optionally supplies
an object whose type defines model-specific `Agate.Diagnostics.diagnostic_terms` methods.

`parameter_overrides` supplies concrete parameter values over the defaults declared in
`definition.parameter_definitions`. A real numeric scalar (excluding `Bool`) fills the resolved storage
shape of a vector or matrix parameter; explicit arrays must match that shape. Runtime grid,
architecture, and scalar precision remain execution choices rather than part of the
scientific definition.
"""
function construct(
    definition::ModelDefinition;
    plankton_pfts=nothing,
    parameter_overrides::NamedTuple=(;),
    diagnostic_provider=nothing,
    sinking_tracers=nothing,
    open_bottom::Bool=true,
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
)
    bgc, _ = _construct_process_definition(
        definition;
        plankton_pfts,
        parameter_overrides,
        diagnostic_provider,
        sinking_tracers,
        open_bottom,
        grid,
        arch,
        scalar_type,
    )
    return bgc
end

"""Replay a recipe using the explicitly selected model provider and family."""
function construct(
    family::AbstractModelFamily,
    recipe::ModelRecipe;
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
)
    bgc, _ = _construct_recipe(family, recipe; grid, arch, scalar_type)
    return bgc
end

"""Construct a family and capture the canonical recipe used for construction."""
function construct_plus_recipe(
    family::AbstractModelFamily;
    plankton_pfts::NamedTuple=(;),
    variant::Symbol=:default,
    parameter_overrides::NamedTuple=(;),
    setting_overrides::NamedTuple=(;),
    sinking_tracers=nothing,
    open_bottom::Bool=true,
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
)
    recipe = capture_model_recipe(
        family;
        plankton_pfts,
        variant,
        parameter_overrides,
        setting_overrides,
        sinking_tracers,
        open_bottom,
    )
    bgc = construct(family, recipe; grid, arch, scalar_type)
    return bgc, recipe
end

function construct_plus_recipe(family::AbstractModelFamily, variant::Symbol; kwargs...)
    return construct_plus_recipe(family; variant, kwargs...)
end

"""Replay a recipe with an explicit family and return its resolved manifest."""
function construct_plus_manifest(
    family::AbstractModelFamily,
    recipe::ModelRecipe;
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
)
    bgc, manifest = _construct_recipe(
        family, recipe; grid, arch, scalar_type, build_manifest=true
    )
    return bgc, manifest
end
