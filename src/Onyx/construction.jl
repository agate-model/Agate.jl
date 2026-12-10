using OceanBioME: BoxModelGrid

import ..Construction

function _construction_inputs(;
    size_structure=DEFAULT_SIZE_STRUCTURE,
    parameters::NamedTuple=(;),
    grid=BoxModelGrid(),
    scalar_type=nothing,
    arch=nothing,
    sinking_tracers=nothing,
    open_bottom::Bool=true,
)
    family = OnyxFamily()
    plankton_realization = Construction.plankton_realization(family, size_structure)

    realization = (;
        plankton_pfts=plankton_realization,
        parameter_overrides=parameters,
        sinking_tracers,
        open_bottom,
    )
    return (; family, realization, execution=(; grid, scalar_type, arch))
end

"""
    construct(; kw...) -> bgc

Construct a size-structured Onyx ecosystem model.

The Onyx model contains phytoplankton and zooplankton roles. `size_structure` defines
the PFTs within each role; the defaults are `P` and `Z`.

In addition to plankton, the Onyx definition includes idealized nutrient (`N`) and
detritus (`D`) cycling. The returned biogeochemistry instance includes a photosynthetically
active radiation (PAR) auxiliary field.

During construction, plankton size (diameter) is used to resolve trait-based parameter
vectors and interaction matrices (e.g. palatability and assimilation efficiency). Interaction
matrices may be overridden explicitly through `parameters`.

Specify PFT sizes as explicit diameter vectors in micrometres, for example
`P=[2.0, 5.0, 10.0]`. Diameters are sorted before SizeClass identities are assigned.
`size_structure` maps the roles `phytoplankton` and `zooplankton` to named PFTs;
unspecified roles inherit their defaults. Use `P=0` to omit an individual PFT or
`zooplankton=0` to omit a complete role. Every present PFT needs at least one
positive diameter. SizeClasses are named `<pft>_<index>`, such as `P_1` and `diat_1`.

Keywords
--------
- `size_structure`: phytoplankton and zooplankton PFTs, supplied as a NamedTuple with
  `phytoplankton` and `zooplankton` fields. Defaults to `P` and `Z` PFTs with two SizeClasses
  each.
- `parameters=(;)`: parameter overrides validated against the Onyx parameter set. Vector
  parameters may be supplied positionally, as partial NamedTuple overrides keyed by realized
  plankton SizeClass identity (for example `P_1`, `diat_1`, or `microzoo_1`), or as allometric
  definitions for diameter-indexed plankton vectors. Interaction matrices such as
  `palatability_matrix` and `assimilation_matrix` are supplied here as explicit consumer-by-prey
  matrices when overriding their derived defaults.
- `grid=BoxModelGrid()`: grid used for architecture inference and default scalar-type selection
- `scalar_type=nothing`: explicit runtime scalar type. When omitted, construction uses `eltype(grid)` or `Float64` if no grid is supplied
- `arch=nothing`: override the architecture (usually inferred from `grid`)
- `sinking_tracers=nothing`: sinking speed overrides, e.g. `(D = 2/day, P_1 = 0.1/day, ...)`
- `open_bottom=true`: whether sinking tracers leave the domain

Returns
-------
An `Oceananigans.Biogeochemistry.AbstractContinuousFormBiogeochemistry` instance.

Example
-------
```julia
using Agate: Onyx

bgc = Onyx.construct()
```

Trait-style allometric parameter overrides may be supplied during construction:

```julia
using Oceananigans.Units: day
using ..Library.Allometry: AllometricParam, PowerLaw

bgc = Onyx.construct(;
    parameters=(;
        maximum_growth_rate=AllometricParam(
            PowerLaw(); prefactor=1 / day, exponent=-0.15
        ),
    ),
)
```
"""
function construct(; kwargs...)
    inputs = _construction_inputs(; kwargs...)
    return Construction.construct(inputs.family; inputs.realization..., inputs.execution...)
end

"""
    construct(recipe::Construction.ModelRecipe; grid=BoxModelGrid(), arch=nothing, scalar_type=nothing) -> bgc

Replay an Onyx recipe in the supplied runtime environment.
"""
function construct(
    recipe::Construction.ModelRecipe; grid=BoxModelGrid(), arch=nothing, scalar_type=nothing
)
    return Construction.construct(OnyxFamily(), recipe; grid, arch, scalar_type)
end

"""
    construct_plus_recipe(; kw...) -> bgc, recipe

Construct Onyx and return the model together with its construction recipe.
The recipe records PFT size realization, authored parameter overrides, sinking
configuration, and open-bottom state. The selected family and Julia environment supply
the model implementation on replay.
"""
function construct_plus_recipe(; kwargs...)
    inputs = _construction_inputs(; kwargs...)
    return Construction.construct_plus_recipe(
        inputs.family; inputs.realization..., inputs.execution...
    )
end
