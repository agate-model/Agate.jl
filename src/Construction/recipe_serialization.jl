using JSON

using ..Components:
    DiameterListSpecification,
    DiameterRangeSpecification,
    PopulationCount,
    canonicalize_diameters
using ..Library.Allometry:
    ConstantParam,
    AllometricParam,
    allometric_relationship_identifier,
    allometric_relationship_from_identifier

const MODEL_RECIPE_SCHEMA = "agate.model_recipe.v0.5"
const SIZED_RECIPE_SCHEMA = "agate.model_recipe.v0.4"
const LEGACY_RECIPE_SCHEMA = "agate.model_recipe.v0.3"

"""Return the latest supported recipe schema, or the schema used to encode a given recipe.

Sized recipes retain their v0.4 representation and content hashes.
"""
recipe_schema() = MODEL_RECIPE_SCHEMA
function recipe_schema(recipe::ModelRecipe)
    counted = any(pfts -> any(spec -> spec isa PopulationCount, pfts), recipe.plankton_pfts)
    return counted ? MODEL_RECIPE_SCHEMA : SIZED_RECIPE_SCHEMA
end

const _RECIPE_DOCUMENT_KEYS = (
    "schema", "family", "formulation", "realization", "content_hash"
)
const _REALIZATION_KEYS = (
    "plankton_pfts",
    "parameter_overrides",
    "setting_overrides",
    "sinking_tracers",
    "open_bottom",
)
const _SUPPORTED_SPACING = (:linear, :log)

function _check_keys(x, allowed, path)
    x isa AbstractDict || throw(ArgumentError("$path must be an object."))
    for key in keys(x)
        key in allowed || throw(ArgumentError("$path has unsupported field $(repr(key))."))
    end
    return x
end

function _complete_object(x, required_keys, path)
    x = _check_keys(x, required_keys, path)
    for key in required_keys
        _required(x, key, path)
    end
    return x
end

function _required(x::AbstractDict, key, path)
    haskey(x, key) || throw(ArgumentError("$path is missing required field $(repr(key))."))
    return x[key]
end

function _string(x, path)
    x isa AbstractString || throw(ArgumentError("$path must be a string."))
    return String(x)
end

function _boolean(x, path)
    x isa Bool || throw(ArgumentError("$path must be a boolean."))
    return x
end

function _count(x, path)
    x isa Integer && !(x isa Bool) || throw(ArgumentError("$path must be an integer."))
    x > 0 || throw(ArgumentError("$path must be a positive integer."))
    return Int(x)
end

_symbol(x, path) = Symbol(_string(x, path))

function _finite_float(x::AbstractFloat)
    isfinite(x) || throw(
        ArgumentError(
            "Recipe serialization supports finite floating-point values; got $x."
        ),
    )
    return Float64(x)
end

function _identifier_string(value, identifier_function, function_name)
    identifier = identifier_function(value)
    identifier isa Symbol || throw(
        ArgumentError("$function_name must return a Symbol; got $(typeof(identifier)).")
    )
    return String(identifier)
end

function _decode_identifier(identifier::Symbol, decoder, path, kind)
    try
        return decoder(Val(identifier))
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("$path has unsupported $kind $(repr(identifier))."))
    end
end

# Encode supported parameter-value types used in durable recipes.
_encode_parameter_value(x::Nothing, ::AbstractString) = nothing
_encode_parameter_value(x::Bool, ::AbstractString) = x
_encode_parameter_value(x::Integer, ::AbstractString) = Int(x)
function _encode_parameter_value(x::AbstractFloat, path::AbstractString)
    isfinite(x) || throw(ArgumentError("$path must be finite; got $x."))
    return Float64(x)
end
function _encode_parameter_value(x::Symbol, ::AbstractString)
    return Dict{String,Any}("kind" => "symbol", "value" => String(x))
end

function _encode_named_parameter_values(values::NamedTuple, path::AbstractString)
    encoded = Dict{String,Any}()
    for (name, value) in pairs(values)
        encoded[String(name)] = _encode_parameter_value(value, "$path.$name")
    end
    return encoded
end

function _encode_parameter_value(x::NamedTuple, path::AbstractString)
    return Dict{String,Any}(
        "kind" => "named", "values" => _encode_named_parameter_values(x, path)
    )
end

function _encode_parameter_value(x::AbstractVector, path::AbstractString)
    all(value -> value isa Real && isfinite(value), x) || throw(
        ArgumentError("$path recipe parameter vectors must contain finite numeric values."),
    )
    return Any[_encode_parameter_value(value, "$path[$i]") for (i, value) in pairs(x)]
end

function _encode_parameter_value(x::AbstractMatrix, path::AbstractString)
    # Without a row, the column count would be lost and [] would decode as a vector.
    if size(x, 1) == 0
        return Dict{String,Any}("kind" => "zero_row_matrix", "columns" => size(x, 2))
    end
    all(value -> value isa Real && isfinite(value), x) || throw(
        ArgumentError(
            "$path recipe parameter matrices must contain finite numeric values."
        ),
    )
    return Any[
        Any[_encode_parameter_value(x[i, j], "$path[$i,$j]") for j in axes(x, 2)] for
        i in axes(x, 1)
    ]
end

function _encode_parameter_value(x::ConstantParam, path::AbstractString)
    return Dict{String,Any}(
        "law" => "constant", "value" => _encode_parameter_value(x.value, "$path.value")
    )
end

function _encode_parameter_value(x::AllometricParam, path::AbstractString)
    return Dict{String,Any}(
        "law" => _identifier_string(
            x.model,
            allometric_relationship_identifier,
            "allometric_relationship_identifier",
        ),
        "coefficients" => _encode_parameter_value(x.coeffs, "$path.coefficients"),
    )
end

function _encode_parameter_value(x, path::AbstractString)
    return throw(ArgumentError("$path has unsupported recipe parameter type $(typeof(x))."))
end

function _decoded_parameter_array(values, path)
    decoded = Any[
        _decode_parameter_value(value, "$path[$i]") for (i, value) in pairs(values)
    ]
    isempty(decoded) && return Float64[]
    rows = map(value -> value isa AbstractVector, decoded)
    any(rows) &&
        !all(rows) &&
        throw(ArgumentError("$path cannot mix scalar values and array rows."))
    if all(rows)
        ncols = length(first(decoded))
        all(row -> length(row) == ncols, decoded) ||
            throw(ArgumentError("$path must be rectangular."))
        T = promote_type(map(eltype, decoded)...)
        T in (Float64, Int, Bool, Symbol) ||
            throw(ArgumentError("$path has unsupported matrix element types."))
        out = Matrix{T}(undef, length(decoded), ncols)
        for i in eachindex(decoded), j in 1:ncols
            out[i, j] = decoded[i][j]
        end
        return out
    end

    T = promote_type(map(typeof, decoded)...)
    T in (Float64, Int, Bool, Symbol) ||
        throw(ArgumentError("$path has unsupported vector element types."))
    return T[decoded...]
end

function _decode_named_parameter_values(mapping, path)
    mapping isa AbstractDict || throw(ArgumentError("$path must be an object."))
    keys_sorted = sort!(String[_string(key, "$path key") for key in keys(mapping)])
    names = Tuple(Symbol(key) for key in keys_sorted)
    values = Tuple(
        _decode_parameter_value(mapping[key], "$path.$key") for key in keys_sorted
    )
    return NamedTuple{names}(values)
end

function _decode_parameter_value(x, path)
    x === nothing && return nothing
    x isa Bool && return x
    x isa Integer && !(x isa Bool) && return Int(x)
    x isa AbstractFloat && return _finite_float(x)
    x isa AbstractVector && return _decoded_parameter_array(x, path)
    x isa AbstractDict ||
        throw(ArgumentError("$path has unsupported JSON value of type $(typeof(x))."))

    if haskey(x, "law")
        law = _symbol(_required(x, "law", path), "$path.law")
        if law === :constant
            _complete_object(x, ("law", "value"), path)
            return ConstantParam(_decode_parameter_value(x["value"], "$path.value"))
        end
        _complete_object(x, ("law", "coefficients"), path)
        model = _decode_identifier(
            law,
            allometric_relationship_from_identifier,
            "$path.law",
            "allometric relationship",
        )
        coefficients = _decode_parameter_value(x["coefficients"], "$path.coefficients")
        coefficients isa NamedTuple ||
            throw(ArgumentError("$path.coefficients must decode to a NamedTuple."))
        return AllometricParam(model, coefficients)
    end

    kind = _string(_required(x, "kind", path), "$path.kind")
    if kind == "symbol"
        _complete_object(x, ("kind", "value"), path)
        return _symbol(x["value"], "$path.value")
    elseif kind == "named"
        _complete_object(x, ("kind", "values"), path)
        return _decode_named_parameter_values(x["values"], "$path.values")
    elseif kind == "zero_row_matrix"
        _complete_object(x, ("kind", "columns"), path)
        ncols = x["columns"]
        ncols isa Integer && !(ncols isa Bool) && 0 <= ncols <= typemax(Int) ||
            throw(ArgumentError("$path.columns must be a nonnegative integer."))
        return zeros(0, Int(ncols))
    end
    return throw(ArgumentError("$path has unsupported parameter value kind $(repr(kind))."))
end

function _encode_parameter_overrides(overrides::NamedTuple, path::AbstractString)
    return _encode_named_parameter_values(overrides, path)
end

_decode_parameter_overrides(x, path) = _decode_named_parameter_values(x, path)

function _encode_pft_specification(spec::PopulationCount)
    return Dict{String,Any}("kind" => "count", "n" => spec.n)
end

function _encode_pft_specification(spec::DiameterListSpecification)
    return Dict{String,Any}(
        "kind" => "list",
        "diameters" => Any[_finite_float(float(value)) for value in spec.diameters],
    )
end

function _encode_pft_specification(spec::DiameterRangeSpecification)
    return Dict{String,Any}(
        "kind" => "range",
        "n" => Int(spec.n),
        "min_esd" => _finite_float(float(spec.min_diameter)),
        "max_esd" => _finite_float(float(spec.max_diameter)),
        "spacing" => String(spec.spacing),
    )
end

function _decode_pft_specification(x, path)
    x isa AbstractDict || throw(ArgumentError("$path must be a PFT specification object."))
    kind = _string(_required(x, "kind", path), "$path.kind")
    if kind == "count"
        _complete_object(x, ("kind", "n"), path)
        return PopulationCount(x["n"])
    elseif kind == "list"
        _complete_object(x, ("kind", "diameters"), path)
        values = x["diameters"]
        values isa AbstractVector ||
            throw(ArgumentError("$path.diameters must be an array."))
        diameters = Float64[]
        for (i, value) in pairs(values)
            value isa Real && !(value isa Bool) ||
                throw(ArgumentError("$path.diameters[$i] must be numeric."))
            push!(diameters, _finite_float(float(value)))
        end
        return canonicalize_diameters(diameters; path).specification
    elseif kind == "range"
        _complete_object(x, ("kind", "n", "min_esd", "max_esd", "spacing"), path)
        spacing = _symbol(x["spacing"], "$path.spacing")
        spacing in _SUPPORTED_SPACING || throw(
            ArgumentError("$path.spacing has unsupported spacing method $(repr(spacing))."),
        )
        min_esd = x["min_esd"]
        max_esd = x["max_esd"]
        min_esd isa Real && !(min_esd isa Bool) ||
            throw(ArgumentError("$path.min_esd must be numeric."))
        max_esd isa Real && !(max_esd isa Bool) ||
            throw(ArgumentError("$path.max_esd must be numeric."))
        return canonicalize_diameters(
            DiameterRangeSpecification(
                _count(x["n"], "$path.n"),
                _finite_float(float(min_esd)),
                _finite_float(float(max_esd)),
                spacing,
            );
            path,
        ).specification
    end
    return throw(ArgumentError("$path has unsupported PFT kind $(repr(kind))."))
end

function _encode_plankton_pfts(plankton_pfts::NamedTuple)
    assigned = Set{Symbol}()
    for (plankton, pfts) in pairs(plankton_pfts)
        pfts isa NamedTuple || throw(
            ArgumentError(
                "Recipe plankton :$plankton PFT realization must be a NamedTuple."
            ),
        )
        for pft in keys(pfts)
            pft in assigned && throw(
                ArgumentError(
                    "Recipe plankton realization assigns PFT :$pft more than once."
                ),
            )
            push!(assigned, pft)
        end
    end
    return Dict{String,Any}(
        String(plankton) => Dict{String,Any}(
            String(pft) => _encode_pft_specification(specification) for
            (pft, specification) in pairs(pfts)
        ) for (plankton, pfts) in pairs(plankton_pfts)
    )
end

function _decode_plankton_pfts(x, path)
    x isa AbstractDict || throw(ArgumentError("$path must be an object."))
    plankton_names = Symbol[]
    plankton_values = Any[]
    assigned = Set{Symbol}()
    for (plankton_key, pfts_raw) in pairs(x)
        plankton = Symbol(plankton_key)
        pfts_raw isa AbstractDict ||
            throw(ArgumentError("$path.$plankton_key must be an object."))

        pft_names = Symbol[]
        specifications = Any[]
        for (pft_key, specification) in pairs(pfts_raw)
            pft = Symbol(pft_key)
            pft in assigned &&
                throw(ArgumentError("$path assigns PFT $(repr(pft)) more than once."))
            push!(assigned, pft)
            push!(pft_names, pft)
            push!(
                specifications,
                _decode_pft_specification(specification, "$path.$plankton_key.$pft_key"),
            )
        end
        push!(plankton_names, plankton)
        push!(plankton_values, NamedTuple{Tuple(pft_names)}(Tuple(specifications)))
    end
    return NamedTuple{Tuple(plankton_names)}(Tuple(plankton_values))
end

function _encode_realization(recipe::ModelRecipe)
    return Dict{String,Any}(
        "plankton_pfts" => _encode_plankton_pfts(recipe.plankton_pfts),
        "parameter_overrides" => _encode_parameter_overrides(
            recipe.parameter_overrides,
            "Recipe document.realization.parameter_overrides",
        ),
        "setting_overrides" => _encode_parameter_overrides(
            recipe.setting_overrides, "Recipe document.realization.setting_overrides"
        ),
        "sinking_tracers" => if isnothing(recipe.sinking_tracers)
            nothing
        else
            _encode_parameter_overrides(
                recipe.sinking_tracers, "Recipe document.realization.sinking_tracers"
            )
        end,
        "open_bottom" => recipe.open_bottom,
    )
end

function _decode_realization(x, path)
    realization = _complete_object(x, _REALIZATION_KEYS, path)
    plankton_pfts = _decode_plankton_pfts(
        realization["plankton_pfts"], "$path.plankton_pfts"
    )
    parameter_overrides = _decode_parameter_overrides(
        realization["parameter_overrides"], "$path.parameter_overrides"
    )
    setting_overrides = _decode_parameter_overrides(
        realization["setting_overrides"], "$path.setting_overrides"
    )
    sinking_tracers = if isnothing(realization["sinking_tracers"])
        nothing
    else
        _decode_parameter_overrides(realization["sinking_tracers"], "$path.sinking_tracers")
    end
    open_bottom = _boolean(realization["open_bottom"], "$path.open_bottom")
    return (;
        plankton_pfts, parameter_overrides, setting_overrides, sinking_tracers, open_bottom
    )
end

"""Encode model configuration with a deterministic content hash.

The hash identifies the recorded family, variant, and construction inputs.
Reproducible execution uses the selected model provider and its resolved Julia environment.
"""
function encode_recipe(recipe::ModelRecipe)
    realization = _encode_realization(recipe)
    schema = recipe_schema(recipe)
    return Dict{String,Any}(
        "schema" => schema,
        "family" => String(recipe.family),
        "formulation" => String(recipe.variant),
        "realization" => realization,
        "content_hash" =>
            _recipe_hash(recipe.family, realization; variant=recipe.variant, schema),
    )
end

"""Decode recipe data and verify its configuration content hash.

Select a model provider explicitly when constructing from the decoded recipe.
"""
function decode_recipe(document::AbstractDict)
    schema = _string(
        _required(document, "schema", "Recipe document"), "Recipe document.schema"
    )
    keys_required = if schema == LEGACY_RECIPE_SCHEMA
        ("schema", "family", "realization", "content_hash")
    elseif schema in (SIZED_RECIPE_SCHEMA, MODEL_RECIPE_SCHEMA)
        _RECIPE_DOCUMENT_KEYS
    else
        throw(ArgumentError("Unsupported Agate recipe schema $(repr(schema))."))
    end
    document = _complete_object(document, keys_required, "Recipe document")
    family_id_value = _symbol(document["family"], "Recipe document.family")
    # From v0.4 onward the schema and its content hash use the original JSON key "formulation".
    variant = _symbol(
        get(document, "formulation", "default"), "Recipe document.formulation"
    )
    realization = _decode_realization(
        document["realization"], "Recipe document.realization"
    )
    recipe = ModelRecipe(
        family_id_value,
        variant,
        realization.plankton_pfts,
        realization.parameter_overrides,
        realization.setting_overrides,
        realization.sinking_tracers,
        realization.open_bottom,
    )
    schema != MODEL_RECIPE_SCHEMA &&
        recipe_schema(recipe) == MODEL_RECIPE_SCHEMA &&
        throw(ArgumentError("Recipe schema $schema does not support population counts."))
    recorded_hash = _string(document["content_hash"], "Recipe document.content_hash")
    recorded_hash ==
    _recipe_hash(family_id_value, _encode_realization(recipe); variant, schema) || throw(
        ArgumentError(
            "Recipe document.content_hash does not match the canonical recipe content."
        ),
    )
    return recipe
end

function decode_recipe(document)
    return throw(
        ArgumentError("Expected an Agate recipe dictionary, got $(typeof(document)).")
    )
end

"""Write a recipe document to `path` as pretty-printed JSON."""
function export_recipe(path::AbstractString, recipe::ModelRecipe)
    document = encode_recipe(recipe)
    open(path, "w") do io
        JSON.json(io, document; pretty=4, omit_empty=false)
        return println(io)
    end
    return path
end

"""Read and decode a recipe document from `path`."""
import_recipe(path::AbstractString) = decode_recipe(JSON.parsefile(path))
