# Flux and product routing

function _validate_flux_ratios(gains, losses, reserved...)
    allunique((reserved..., keys(gains)..., keys(losses)...)) ||
        throw(ArgumentError("coupled pools must be distinct"))
    for ratio in (values(gains)..., values(losses)...)
        ratio isa Symbol && continue
        ratio isa Tuple{Vararg{Symbol}} && !isempty(ratio) || throw(
            ArgumentError(
                "flux ratios must be parameter Symbols or nonempty tuples of parameter Symbols",
            ),
        )
    end
    return nothing
end

"""
    FluxCoupling(; gains=(;), losses=(;), factors=(;))

Add pool gains and losses proportional to the magnitude of an existing flux.
In a process's `couplings`, key each coupling by the component supplying the flux.

- `Growth` uses each resource's actual withdrawal, including its share of a
  multi-source demand. A plankton key uses its retained biomass gain.
- `Mortality` uses the dying plankton's reference biomass loss.
- `Consumption` uses the resource's gross loss before assimilation.

For a multi-state plankton, only the reference state drives these changes.
Each destination maps to a nonnegative scalar parameter or a tuple of such
parameters to multiply. For example, `losses=(C=:ratio, A=(:ratio, :charge))`
withdraws `ratio` units of C and `ratio * charge` units of A per unit of flux.
Optional `factors` multiply only these additional transfers. They leave the
driving flux unchanged. Added routes never trigger further couplings.
The model author is responsible for balancing the additional transfers.

```julia
Growth(;
    plankton=:P,
    reference_resource=:C,
    additional_resources=(phosphorus=:PO4,),
    couplings=(PO4=FluxCoupling(gains=(O2=:oxygen_per_phosphorus,)),),
)
```
"""
struct FluxCoupling
    gains::NamedTuple
    losses::NamedTuple
    factors::NamedTuple

    function FluxCoupling(;
        gains::NamedTuple=(;), losses::NamedTuple=(;), factors::NamedTuple=(;)
    )
        isempty(gains) &&
            isempty(losses) &&
            throw(ArgumentError("a flux coupling requires a gain or loss"))
        _validate_flux_ratios(gains, losses)
        return new(
            _canonical_namedtuple(gains),
            _canonical_namedtuple(losses),
            _canonical_factors(factors),
        )
    end
end

function _canonical_couplings(couplings::NamedTuple)
    all(c -> c isa FluxCoupling, values(couplings)) ||
        throw(ArgumentError("process couplings must be FluxCoupling values"))
    return _canonical_namedtuple(couplings)
end

"""
    CoupledProduct(pool; divert_to=nothing, fraction=nothing, gains=(;), losses=(;),
                   factors=(;), couplings=(;))

Use one elemental product flux to drive simultaneous changes in other pools.
Use in place of a pool symbol in `Products` or as a `Remineralization` destination.
For incoming flux ``J``, optionally divert ``fJ`` to a second pool of the same
element and deliver ``(1-f)J`` to `pool`. Bind `fraction` to a scalar parameter
in [0, 1]. Specify `gains` and `losses` as in
[`FluxCoupling`](@ref Agate.Processes.FluxCoupling). Each ratio multiplies the
diverted flux, or all of ``J`` without diversion. The caller specifies the
elemental balance of these additional changes.

Product `factors` multiply delivery before any diversion, including the
associated transfers. They leave the source loss unchanged. The model
author must account for any deficit or excess when the multiplier differs
from one. Use named `couplings` to apply factors independently to additional
transfers while retaining the primary product.

```julia
CoupledProduct(
    :PO4;
    couplings=(
        respiration=FluxCoupling(;
            losses=(O2=:oxygen_per_phosphorus,),
            factors=(oxygen=Threshold(>; any_of=(O2=:critical_oxygen,)),),
        ),
    ),
)
```

For example, `CoupledProduct(:P; divert_to=:bound_P, fraction=:bound_fraction,
losses=(C=:carbon_per_phosphorus,))` binds carbon when phosphorus is stored.
Use `CoupledProduct(:P; gains=(C=:carbon_per_phosphorus,))` for its release.
"""
struct CoupledProduct
    pool::Symbol
    divert_to::Union{Nothing,Symbol}
    fraction::Union{Nothing,Symbol}
    gains::NamedTuple
    losses::NamedTuple
    factors::NamedTuple
    couplings::NamedTuple

    function CoupledProduct(
        pool::Symbol;
        divert_to::Union{Nothing,Symbol}=nothing,
        fraction::Union{Nothing,Symbol}=nothing,
        gains::NamedTuple=(;),
        losses::NamedTuple=(;),
        factors::NamedTuple=(;),
        couplings::NamedTuple=(;),
    )
        isnothing(divert_to) == isnothing(fraction) ||
            throw(ArgumentError("specify both divert_to and fraction or neither"))
        _validate_flux_ratios(gains, losses, pool, divert_to)
        couplings = _canonical_couplings(couplings)
        for coupling in values(couplings)
            _validate_flux_ratios(coupling.gains, coupling.losses, pool, divert_to)
        end
        return new(
            pool,
            divert_to,
            fraction,
            _canonical_namedtuple(gains),
            _canonical_namedtuple(losses),
            _canonical_factors(factors),
            couplings,
        )
    end
end

const ProductTarget = Union{Symbol,CoupledProduct}
_product_pool(target::Symbol) = target
_product_pool(target::CoupledProduct) = target.pool

_ratio_bindings(pool, ratio::Symbol) = (Symbol(:ratio_, pool) => ratio,)
function _ratio_bindings(pool, ratios::Tuple)
    return Tuple(Symbol(:factor_, i, :_, pool) => ratio for (i, ratio) in pairs(ratios))
end

function authored_parameter_bindings(target::Union{CoupledProduct,FluxCoupling})
    ratios = (;
        (
            binding for dest in (target.gains, target.losses) for
            (pool, ratio) in pairs(dest) for binding in _ratio_bindings(pool, ratio)
        )...
    )
    if target isa CoupledProduct && !isnothing(target.fraction)
        return (; fraction=target.fraction, ratios...)
    end
    return ratios
end

"""Conservative allocation of one process flux among named destinations.

An element-to-pool mapping routes each represented Element from a plankton component.
For `N` products, bind exactly `N - 1` fractions. The product omitted from
`fractions` receives the balance, regardless of destination order.

Fractions are scalar by default. For `Mortality`, set `fraction_axes` for each
fraction that varies by dying plankton class. Scalar and indexed fractions
can be combined and must sum to at most one for each class.

```julia
Products(
    (solid=:PON, dissolved=:DON);
    fractions=(solid=:mortality_particulate_fraction,),
    fraction_axes=(solid=:plankton,),
)
```
"""
struct Products{Destinations,Fractions,FractionAxes}
    destinations::Destinations
    fractions::Fractions
    fraction_axes::FractionAxes
end

function _canonical_product_destination(destination)
    destination isa ProductTarget && return destination
    destination isa NamedTuple || throw(
        ArgumentError(
            "product destinations must be pool Symbols, CoupledProducts or element mappings",
        ),
    )
    isempty(destination) &&
        throw(ArgumentError("multi-element product destinations cannot be empty"))
    all(component -> component isa ProductTarget, values(destination)) || throw(
        ArgumentError(
            "multi-element product destinations must map elements to pool Symbols or CoupledProducts",
        ),
    )
    names = sort!(collect(keys(destination)); by=String)
    return NamedTuple{Tuple(names)}(Tuple(getproperty(destination, name) for name in names))
end

function Products(
    destinations::NamedTuple;
    fractions::NamedTuple=NamedTuple(),
    fraction_axes::NamedTuple=NamedTuple(),
)
    isempty(destinations) && throw(ArgumentError("product destinations cannot be empty"))

    destination_names = sort!(collect(keys(destinations)); by=String)
    canonical_destination_values = Tuple(
        _canonical_product_destination(getproperty(destinations, name)) for
        name in destination_names
    )
    canonical_destinations = NamedTuple{Tuple(destination_names)}(
        canonical_destination_values
    )

    nested = first(canonical_destination_values) isa NamedTuple
    all(
        destination -> (destination isa NamedTuple) == nested, canonical_destination_values
    ) || throw(
        ArgumentError(
            "product destinations cannot mix scalar and multi-element destinations"
        ),
    )
    if nested
        elements = keys(first(canonical_destination_values))
        all(destination -> keys(destination) == elements, canonical_destination_values) ||
            throw(ArgumentError("multi-element products must declare the same elements"))
    end

    fraction_names = sort!(collect(keys(fractions)); by=String)
    all(name -> name in keys(canonical_destinations), fraction_names) || throw(
        ArgumentError(
            "product `fractions` must be keyed by product names declared in destinations",
        ),
    )
    all(value -> value isa Symbol, values(fractions)) ||
        throw(ArgumentError("product `fractions` values must be parameter Symbols"))
    canonical_fractions = NamedTuple{Tuple(fraction_names)}(
        Tuple(getproperty(fractions, name) for name in fraction_names)
    )

    nproducts = length(canonical_destinations)
    nfractions = length(canonical_fractions)
    if nproducts == 1
        nfractions == 0 ||
            throw(ArgumentError("single-product allocations do not take fractions"))
    elseif nfractions != nproducts - 1
        throw(
            ArgumentError(
                "products has $nproducts destinations but $nfractions fractions; specify exactly " *
                "$(nproducts - 1) fractions so the omitted product receives the conservative balance",
            ),
        )
    end

    for (product, axis) in pairs(fraction_axes)
        hasproperty(canonical_fractions, product) || throw(
            ArgumentError(
                "product :$product in `fraction_axes` must have an explicit fraction"
            ),
        )
        axis === :plankton ||
            throw(ArgumentError("fraction axis for product :$product must be :plankton"))
    end
    return Products(
        canonical_destinations, canonical_fractions, _canonical_namedtuple(fraction_axes)
    )
end

function Products(destinations::NamedTuple, fractions::NamedTuple)
    return Products(destinations; fractions)
end
Products(destination::ProductTarget) = Products((product=destination,))

function authored_parameter_bindings(products::Products)
    return isempty(products.fractions) ? NamedTuple() : (fraction=products.fractions,)
end

_canonical_products(::Nothing) = nothing
_canonical_products(products::Products) = products
_canonical_products(destination::ProductTarget) = Products(destination)

function _canonical_factors(factors::NamedTuple)
    all(factor -> factor isa AbstractFactor, values(factors)) ||
        throw(ArgumentError("process `factors` values must be process factors"))
    return _canonical_namedtuple(factors)
end

# Scientific processes

"""
    ExternalSource()

Supply an implicit element of `Growth` entirely from outside the model.
With `additional_resources=(nitrogen=ExternalSource(), phosphorus=:PO4)`,
growth draws phosphorus from `PO4` without withdrawing nitrogen from a modeled pool.
The external input equals gross growth times the elemental ratio, including
the share released in products. Growth factors still determine limitation.
"""
struct ExternalSource end

"""
    GrowthRateLimit(Linear(); resource, rate_basis=:gross, bindings=(;))

Limit specific growth after applying all growth factors. The ceiling is
``Y k \\max(0, R)``, where ``R`` is the concentration in the named `resource` pool,
`uptake_coefficient` is the scalar ``k`` and `resource_yield` is the positive
plankton-specific yield ``Y``. The limit itself never withdraws the resource.

The default `:gross` caps uptake before product routing. Use `:retained` to cap
biomass production after release to products. Zero retention then stops uptake.
"""
struct GrowthRateLimit
    formulation::LinearGrowthLimit
    resource::Symbol
    rate_basis::Symbol
    bindings::NamedTuple

    function GrowthRateLimit(
        ::Linear;
        resource::Symbol,
        rate_basis::Symbol=:gross,
        bindings::NamedTuple=NamedTuple(),
    )
        rate_basis in (:gross, :retained) ||
            throw(ArgumentError("GrowthRateLimit rate_basis must be :gross or :retained"))
        return new(LinearGrowthLimit(), resource, rate_basis, _canonical_bindings(bindings))
    end
end

authored_parameter_bindings(limit::GrowthRateLimit) = limit.bindings

"""Plankton growth with elemental resources and optional multiplicative factors.

`Growth(; ...)` multiplies the maximum rate by each factor. Optionally pass
`rate_limit=GrowthRateLimit(Linear(); resource=:O2)` to cap the resulting rate.
`Growth(Photoacclimation(Geider(); driver=:PAR); ...)` applies factors before
light limitation and evolves chlorophyll alongside carbon.

`additional_resources` supplies implicitly represented Elements declared by participating
`Plankton.composition` mappings. Each plankton consumes only its own implicit Elements;
the reference Element is supplied by `reference_resource`.
For an implicit element, use one pool name or a tuple of pool names matching
exactly one `CappedSum` or multi-source `NutrientResponse` in the growth factors.
Use `ExternalSource()` when the entire supply comes from outside the model.
Explicit prognostic elemental states are updated by independent processes such as
`NutrientUptake`. Products route gross uptake before biomass retention.
Use `couplings` with [`FluxCoupling`](@ref Agate.Processes.FluxCoupling) for
additional transfers driven by individual withdrawals or retained production.
"""
struct Growth{
    Formulation<:AbstractFormulation,
    Factors<:NamedTuple,
    AdditionalResources<:NamedTuple,
    ProductRouting,
    RateLimit,
} <: AbstractProcess
    formulation::Formulation
    plankton::Tuple
    factors::Factors
    reference_resource::Symbol
    additional_resources::AdditionalResources
    products::ProductRouting
    couplings::NamedTuple
    rate_limit::RateLimit
    bindings::NamedTuple

    function Growth(
        formulation::Union{FactorizedGrowth,Photoacclimation}=FactorizedGrowth();
        plankton,
        reference_resource::Symbol,
        factors::NamedTuple=NamedTuple(),
        rate_limit::Union{Nothing,GrowthRateLimit}=nothing,
        additional_resources::NamedTuple=NamedTuple(),
        products=nothing,
        couplings::NamedTuple=NamedTuple(),
        bindings::NamedTuple=NamedTuple(),
    )
        if !isnothing(rate_limit)
            formulation isa FactorizedGrowth ||
                throw(ArgumentError("rate_limit requires factorized growth"))
            rate_limit.rate_basis === :retained &&
                isnothing(products) &&
                throw(ArgumentError("a retained growth rate limit requires products"))
        end
        for resource in values(additional_resources)
            resource isa ExternalSource && continue
            _canonical_participants(:additional_resources, resource)
        end
        factors = _canonical_factors(factors)
        additional_resources = _canonical_namedtuple(additional_resources)
        products = _canonical_products(products)
        return new{
            typeof(formulation),
            typeof(factors),
            typeof(additional_resources),
            typeof(products),
            typeof(rate_limit),
        }(
            formulation,
            _canonical_participants(:plankton, plankton),
            factors,
            reference_resource,
            additional_resources,
            products,
            _canonical_couplings(couplings),
            rate_limit,
            _canonical_bindings(bindings),
        )
    end
end

authored_parameter_bindings(process::Growth) = process.bindings

"""Return whether `factor` is scientifically applicable to `process`."""
factor_applicable(::AbstractProcess, ::AbstractFactor) = true
factor_applicable(::AbstractProcess, ::Union{Light,QuotaResponse}) = false
factor_applicable(::Growth{FactorizedGrowth}, ::Light) = true
factor_applicable(::Growth, ::QuotaResponse) = true
factor_applicable(process::AbstractProcess, ::MultiSourceFactor) = process isa Growth

"""Independent external nutrient uptake into one plankton inventory state.

The plankton reference state scales uptake capacity but is not itself transferred.
Omitted bindings use the local requirement names. Bind shared parameters explicitly
at every use, including quota bounds shared with `QuotaResponse`.
"""
struct NutrientUptake <: AbstractProcess
    formulation::QuotaRegulatedMonod
    plankton::Symbol
    target_state::Symbol
    resource::Symbol
    bindings::NamedTuple

    function NutrientUptake(
        formulation::QuotaRegulatedMonod;
        plankton::Symbol,
        target_state::Symbol,
        resource::Symbol,
        bindings::NamedTuple=NamedTuple(),
    )
        return new(
            formulation, plankton, target_state, resource, _canonical_bindings(bindings)
        )
    end
end

authored_parameter_bindings(process::NutrientUptake) = process.bindings

const GrazingFormulation = Union{PreferentialGrazing,IvlevGrazing,LinearGrazing}
const ConsumptionFormulation = Union{GrazingFormulation,HeterotrophicConsumption}

"""Consumer-resource process with optional factors and unassimilated products.

For `PreferentialGrazing` and `IvlevGrazing`, `maximum_rate` is one consumer-level ingestion
capacity shared across all declared prey. `Linear()` applies an independent grazing `rate`
to each consumer-resource link in inverse-concentration inverse-time units.
For `HeterotrophicConsumption`, `maximum_rate` is one consumer-level uptake capacity
shared across substitutable substrates. When one living-prey consumption process
routes multi-element unassimilated products from multiple resources,
its destinations cover the union of their represented Elements.

By default, `assimilation_basis=:prey` retains the same fraction of each prey
element. Implicit consumer ratios must match the corresponding prey ratios.
For fixed-composition grazing, `assimilation_basis=:consumer` retains elements
in the consumer's proportions. Per unit of prey reference biomass, the products
receive ``q_{prey} - a q_{consumer}`` for assimilation efficiency ``a``. An absent
element has ratio zero. This option requires `unassimilated_products` and
rejects deficits on links with positive palatability.

For living prey, `fixed_links=true` omits grazing rates and their diagnostic
terms where palatability is exactly zero after construction overrides. Matrix
labels and declared edges are preserved. Retained links can become zero.
Reconstruct to activate an omitted link, or keep the default `fixed_links=false`
when calibrating the food web. Treat the configured parameter arrays as read-only.
Use `couplings` with [`FluxCoupling`](@ref Agate.Processes.FluxCoupling) to link
pool changes to gross resource losses.
"""
struct Consumption{
    Formulation<:ConsumptionFormulation,Factors<:NamedTuple,ProductRouting
} <: AbstractProcess
    formulation::Formulation
    consumers::Tuple
    resources::Tuple
    factors::Factors
    products::ProductRouting
    couplings::NamedTuple
    bindings::NamedTuple
    assimilation_basis::Symbol
    fixed_links::Bool

    function Consumption(
        formulation::ConsumptionFormulation;
        consumers,
        resources,
        factors::NamedTuple=NamedTuple(),
        unassimilated_products=nothing,
        couplings::NamedTuple=NamedTuple(),
        bindings::NamedTuple=NamedTuple(),
        assimilation_basis::Symbol=:prey,
        fixed_links::Bool=false,
    )
        fixed_links &&
            !(formulation isa GrazingFormulation) &&
            throw(ArgumentError("fixed_links requires living prey"))
        assimilation_basis in (:prey, :consumer) ||
            throw(ArgumentError("assimilation_basis must be :prey or :consumer"))
        if assimilation_basis === :consumer
            formulation isa GrazingFormulation ||
                throw(ArgumentError("consumer-based assimilation requires living prey"))
            isnothing(unassimilated_products) && throw(
                ArgumentError(
                    "consumer-based assimilation requires unassimilated_products"
                ),
            )
        end
        factors = _canonical_factors(factors)
        products = _canonical_products(unassimilated_products)
        return new{typeof(formulation),typeof(factors),typeof(products)}(
            formulation,
            _canonical_participants(:consumers, consumers),
            _canonical_participants(:resources, resources),
            factors,
            products,
            _canonical_couplings(couplings),
            _canonical_bindings(bindings),
            assimilation_basis,
            fixed_links,
        )
    end
end

Consumption(::Linear; kwargs...) = Consumption(LinearGrazing(); kwargs...)

authored_parameter_bindings(process::Consumption) = process.bindings

"""Type alias for living-prey consumption."""
const Grazing = Consumption{<:GrazingFormulation}

"""Plankton mortality process with optional multiplicative factors and products.

Select `Linear()` or `Quadratic()`. To apply the law only above a threshold,
bind `minimum_biomass` as in
`Mortality(Linear(); plankton=:P, bindings=(rate=:m, minimum_biomass=:floor))`.
Both parameters are indexed by plankton class. With reference biomass ``B`` and
excess ``E = \\max(0, B - B_{\\min})``, the losses for inventory ``B_i`` are

```math
L_i = m E \\frac{B_i}{B}, \\qquad L_i = q E^2 \\frac{B_i}{B}.
```

With a threshold, losses and specific rates are zero at or below it. Without a
threshold, the linear specific rate remains ``m`` even at zero biomass.

Factors modify the shared specific loss intensity, including all state losses and product fluxes.
When one mortality process routes multi-element products from multiple plankton, its
destinations cover the union of their represented Elements.
An external formulation defines `parameter_requirements` and a
`process_rate(formulation, inventory, reference, parameter_values...)` method.
The process retains the same conservative routing across all formulations.
Use `couplings` with [`FluxCoupling`](@ref Agate.Processes.FluxCoupling) to link
pool changes to reference biomass losses.
"""
struct Mortality{Formulation<:AbstractFormulation,Factors<:NamedTuple,ProductRouting} <:
       AbstractProcess
    formulation::Formulation
    plankton::Tuple
    factors::Factors
    products::ProductRouting
    couplings::NamedTuple
    bindings::NamedTuple

    function Mortality(
        formulation::AbstractFormulation;
        plankton,
        factors::NamedTuple=NamedTuple(),
        products=nothing,
        couplings::NamedTuple=NamedTuple(),
        bindings::NamedTuple=NamedTuple(),
    )
        factors = _canonical_factors(factors)
        products = _canonical_products(products)
        return new{typeof(formulation),typeof(factors),typeof(products)}(
            formulation,
            _canonical_participants(:plankton, plankton),
            factors,
            products,
            _canonical_couplings(couplings),
            _canonical_bindings(bindings),
        )
    end
end

Mortality(::Linear; kwargs...) = Mortality(LinearMortality(); kwargs...)
Mortality(::Quadratic; kwargs...) = Mortality(QuadraticMortality(); kwargs...)

authored_parameter_bindings(process::Mortality) = process.bindings

"""Remove material from a single pool without a tracked destination.

`Loss(Linear(); source=:D)` removes material at a specific `rate`.
Other formulations can read additional pools, as in
`Loss(ParticleScavenging(); source=:FeT, particles=:POC)`.
Optional `factors` multiply the flux and `bindings` rename its parameters.
"""
struct Loss{Formulation<:AbstractFormulation,Inputs<:NamedTuple,Factors<:NamedTuple} <:
       AbstractProcess
    formulation::Formulation
    source::Symbol
    inputs::Inputs
    factors::Factors
    bindings::NamedTuple

    function Loss(
        formulation::AbstractFormulation;
        source::Symbol,
        factors::NamedTuple=NamedTuple(),
        bindings::NamedTuple=NamedTuple(),
        inputs...,
    )
        pools = _loss_inputs(formulation; inputs...)
        source in values(pools) &&
            throw(ArgumentError("loss inputs must differ from the source pool"))
        factors = _canonical_factors(factors)
        return new{typeof(formulation),typeof(pools),typeof(factors)}(
            formulation, source, pools, factors, _canonical_bindings(bindings)
        )
    end
end

Loss(::Linear; kwargs...) = Loss(LinearLoss(); kwargs...)
_loss_inputs(::LinearLoss) = NamedTuple()
_loss_inputs(::ParticleScavenging; particles::Symbol) = (; particles)
authored_parameter_bindings(process::Loss) = process.bindings

"""Transfer material from one or more source pools to a destination of the same element.

Optional multiplicative `factors` scale each source flux before it is subtracted from
the source and added to the destination. For example, `Temperature(Q10())` shares a
temperature response across sources and `Temperature(Q10(:source))` uses one Q₁₀ per source.
"""
struct Remineralization{Factors<:NamedTuple} <: AbstractProcess
    formulation::LinearRemineralization
    sources::Tuple
    destination::ProductTarget
    factors::Factors
    bindings::NamedTuple

    function Remineralization(
        ::Linear;
        sources,
        destination,
        factors::NamedTuple=NamedTuple(),
        bindings::NamedTuple=NamedTuple(),
    )
        destination isa ProductTarget || throw(
            ArgumentError(
                "remineralization `destination` must be a Symbol or CoupledProduct"
            ),
        )
        factors = _canonical_factors(factors)
        return new{typeof(factors)}(
            LinearRemineralization(),
            _canonical_participants(:sources, sources),
            destination,
            factors,
            _canonical_bindings(bindings),
        )
    end
end

factor_applicable(::Remineralization, ::Light) = true
authored_parameter_bindings(process::Remineralization) = process.bindings

"""Return the scientific formulation carried by a process, factor or rate limit.

Processes resolve `Linear()` and `Quadratic()` to process-specific formulations at construction.
"""
formulation(node::Union{AbstractProcess,AbstractFactor,GrowthRateLimit}) = node.formulation

"""Return the named multiplicative factors attached to a process, product or coupling."""
factors(node::Union{CoupledProduct,FluxCoupling}) = node.factors
factors(::AbstractProcess) = NamedTuple()
function factors(process::Union{Growth,Consumption,Mortality,Loss,Remineralization})
    return process.factors
end

_flux_couplings(::AbstractProcess) = (;)
_flux_couplings(process::Union{Growth,Consumption,Mortality}) = process.couplings

process_products(::AbstractProcess) = nothing
process_products(process::Union{Growth,Consumption,Mortality}) = process.products
product_path(::Union{Growth,Mortality}) = (:products,)
product_path(::Consumption) = (:unassimilated_products,)

_resource_pools(::ExternalSource) = ()
_resource_pools(resource::Symbol) = (resource,)
_resource_pools(resources::Tuple) = resources

"""Return canonical participant roles for an authored scientific process."""
function participants(process::Growth)
    pools = Iterators.flatten(map(_resource_pools, values(process.additional_resources)))
    resources = (process.reference_resource, pools...)
    return (plankton=process.plankton, resource=resources)
end
function participants(process::NutrientUptake)
    return (plankton=(process.plankton,), resource=(process.resource,))
end
function participants(process::Consumption)
    return (consumer=process.consumers, resource=process.resources)
end
participants(process::Mortality) = (plankton=process.plankton,)
function participants(process::Loss)
    return (; source=(process.source,), map(tuple, process.inputs)...)
end
function participants(process::Remineralization)
    return (source=process.sources, destination=(_product_pool(process.destination),))
end

# Model definition

"""
    ModelDefinition(; components, processes, parameter_definitions=nothing)

Define the model's components, processes and named parameter defaults.
A formulation declares its parameter requirements. The bindings on a process or
factor connect each requirement to a name in `parameter_definitions`.
"""
struct ModelDefinition{ComponentMap,ProcessMap,ParameterDefinitions}
    components::ComponentMap
    processes::ProcessMap
    parameter_definitions::ParameterDefinitions
end

function ModelDefinition(;
    components::NamedTuple, processes::NamedTuple, parameter_definitions=nothing
)
    return ModelDefinition(components, processes, parameter_definitions)
end

function ModelDefinition(family::AbstractModelFamily)
    return ModelDefinition(;
        components=component_definitions(family),
        processes=process_definitions(family),
        parameter_definitions=parameter_definitions(family),
    )
end
