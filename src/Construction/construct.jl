using OceanBioME: BoxModelGrid, setup_velocity_fields

using Adapt: adapt

import Oceananigans

using Oceananigans.Architectures: architecture, child_architecture, CPU, GPU

using ..ModelFamilies:
    AbstractModelFamily, default_components, plankton_roles, production_processes

using ..Components: canonicalize_plankton_realization, realize_model_layout, model_metadata

using ..Processes:
    ModelDefinition,
    canonicalize_model,
    driver_identities,
    build_parameter_plan,
    parameter_plan_metadata

using ..Compilation: CompileContext, compile_model_tendencies, model_process_rates

# Validate scientific declarations once, while realized process metadata is available.
function _validate_production_processes(mappings, processes)
    mappings isa NamedTuple ||
        throw(ArgumentError("Production mappings must be a NamedTuple."))
    isempty(mappings) && return mappings
    by_name = Dict(entry.name => entry for entry in processes)
    for (selector, mapping) in pairs(mappings)
        selector in (:NPP, :Photosynthesis, :Respiration) ||
            throw(ArgumentError("Unknown production selector :$selector."))
        mapping isa NamedTuple && !isempty(mapping) || throw(
            ArgumentError("Production mapping :$selector must be a nonempty NamedTuple."),
        )
        for (name, sign) in pairs(mapping)
            haskey(by_name, name) || throw(ArgumentError("Unknown mapped process :$name."))
            sign isa Integer && !(sign isa Bool) && sign in (-1, 1) ||
                throw(ArgumentError("Production coefficients must be +1 or -1."))
            all(spec -> hasproperty(spec.participants, :plankton), by_name[name].rates) ||
                throw(
                    ArgumentError(
                        "Mapped process :$name must identify a :plankton participant."
                    ),
                )
        end
    end
    return mappings
end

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

"""Normalize named-family `(n=0,)` shorthand to one implicit SizeClass (`nothing`)."""
@inline function normalize_pft_size_structure(specification)
    specification isa NamedTuple || return specification
    keys(specification) == (:n,) || return specification
    n = specification.n
    return n isa Integer && !(n isa Bool) && n == 0 ? nothing : specification
end

"""Translate a family's user-facing plankton roles into canonical logical PFT realization."""
function plankton_realization(family::AbstractModelFamily, size_structure)
    size_structure isa NamedTuple ||
        throw(ArgumentError("size_structure must be a NamedTuple"))
    roles = plankton_roles(family)
    role_names = keys(roles)
    Set(keys(size_structure)) == Set(role_names) ||
        throw(ArgumentError("size_structure must define exactly $(collect(role_names))"))

    component_names = Tuple(values(roles))
    component_values = ntuple(length(role_names)) do i
        role = role_names[i]
        pfts = getproperty(size_structure, role)
        pfts isa NamedTuple ||
            throw(ArgumentError("size_structure.$role must be a NamedTuple"))
        return NamedTuple{keys(pfts)}(
            Tuple(normalize_pft_size_structure(value) for value in values(pfts))
        )
    end
    authored = NamedTuple{component_names}(component_values)
    return canonicalize_plankton_realization(default_components(family), authored)
end

function _realize_process_definition(
    definition, ::Type{T}; plankton_pfts=nothing, auxiliary_fields::Tuple=()
) where {T<:Real}
    plankton_pfts = canonicalize_plankton_realization(definition.components, plankton_pfts)
    return realize_model_layout(
        definition.components, plankton_pfts; scalar_type=T, auxiliary_fields
    )
end

function _construct_process_definition(
    definition::ModelDefinition;
    plankton_pfts=nothing,
    parameter_overrides::NamedTuple=(;),
    model_settings::NamedTuple=(;),
    production_mapping=nothing,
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
    isnothing(definition.parameters) &&
        !isempty(canonical.parameter_bindings) &&
        throw(
            ArgumentError(
                "construct(definition) requires ModelDefinition.parameters for the declared process parameter slots.",
            ),
        )
    auxiliary_fields = driver_identities(canonical)
    layout = _realize_process_definition(canonical, T; plankton_pfts, auxiliary_fields)
    validate_sinking_tracers(sinking_tracers, layout)
    sinking_tracers = convert_sinking_tracers(T, sinking_tracers)
    validate_sinking_tracers(sinking_tracers, layout)
    tracer_names = layout.tracer_order
    parameter_plan = build_parameter_plan(canonical, layout)
    prepared = _prepare_parameter_realization(
        canonical, layout, parameter_plan, parameter_overrides; derivation_owner
    )
    resolved_parameters = prepared.values
    constraints = prepared.constraints
    explicit_override_keys = prepared.explicit_override_keys

    runtime_parameters = runtime_parameter_values(parameter_plan, resolved_parameters)
    compile_context = CompileContext(canonical, layout, parameter_plan)
    process_rates = model_process_rates(compile_context)
    mapping = if isnothing(production_mapping)
        production_processes(derivation_owner)
    else
        production_mapping
    end
    mappings = _validate_production_processes(mapping, process_rates)
    equations = compile_model_tendencies(process_rates; target_order=tracer_names)
    metadata = merge(
        model_metadata(
            layout;
            parameter_axes=parameter_plan_metadata(canonical, parameter_plan),
            parameter_constraints=constraints,
        ),
        (; model_settings, process_rates, production_processes=mappings),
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

    return on_architecture(arch, bgc), manifest, prepared
end

function _construct_family_model(
    family::AbstractModelFamily,
    realization::NamedTuple;
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
    build_manifest::Bool=false,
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
        model_settings,
        grid,
        arch,
        scalar_type,
        build_manifest,
        derivation_owner=family,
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
    realization = _family_realization(recipe)
    return _construct_family_model(
        family, realization; grid, arch, scalar_type, build_manifest
    )
end

function _construct_family_model(
    family::AbstractModelFamily;
    plankton_pfts::NamedTuple,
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
    return _construct_family_model(family, realization; grid, arch, scalar_type)
end

"""
    construct(family::AbstractModelFamily;
              plankton_pfts, parameter_overrides=(;), setting_overrides=(;),
              sinking_tracers=nothing, open_bottom=true, grid=nothing,
              arch=nothing, scalar_type=nothing) -> bgc

Construct a model family from its resolved family realization. This is the
supported construction seam for external family packages after their own user-facing
constructor syntax has been translated into the nested `plankton_pfts` mapping, process
parameter overrides, and family-level setting overrides. Runtime grid, architecture, and scalar
precision remain execution choices.
"""
function construct(family::AbstractModelFamily; kwargs...)
    bgc, _, _ = _construct_family_model(family; kwargs...)
    return bgc
end

"""
    construct(definition::ModelDefinition; kwargs...) -> bgc

Construct a model directly from authored components, named processes, and parameter
definitions. `plankton_pfts` optionally replaces each logical plankton component's intrinsic
size structure with the same named PFT realization vocabulary used by model families.
Process participation determines interaction axes and required auxiliary drivers, and runtime
tracer equations are compiled during setup. `production_mapping` optionally supplies
explicit production and respiration mappings in the format documented by
`ModelFamilies.production_processes`.

`parameter_overrides` supplies concrete parameter values over the defaults declared in
`definition.parameters`. A real numeric scalar (excluding `Bool`) fills the resolved storage
shape of a vector or matrix parameter; explicit arrays must match that shape. Runtime grid,
architecture, and scalar precision remain execution choices rather than part of the
scientific definition.
"""
function construct(
    definition::ModelDefinition;
    plankton_pfts=nothing,
    parameter_overrides::NamedTuple=(;),
    production_mapping=nothing,
    sinking_tracers=nothing,
    open_bottom::Bool=true,
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
)
    bgc, _, _ = _construct_process_definition(
        definition;
        plankton_pfts,
        parameter_overrides,
        production_mapping,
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
    bgc, _, _ = _construct_recipe(family, recipe; grid, arch, scalar_type)
    return bgc
end

"""Construct a family and capture the canonical recipe used for construction."""
function construct_plus_recipe(
    family::AbstractModelFamily;
    plankton_pfts::NamedTuple,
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
        parameter_overrides,
        setting_overrides,
        sinking_tracers,
        open_bottom,
    )
    bgc = construct(family, recipe; grid, arch, scalar_type)
    return bgc, recipe
end

"""Replay a recipe with an explicit family and return its resolved manifest."""
function construct_plus_manifest(
    family::AbstractModelFamily,
    recipe::ModelRecipe;
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
)
    bgc, manifest, _ = _construct_recipe(
        family, recipe; grid, arch, scalar_type, build_manifest=true
    )
    return bgc, manifest
end
