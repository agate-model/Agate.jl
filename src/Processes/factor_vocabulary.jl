"""Abstract supertype for scientific process objects."""
abstract type AbstractProcess end

"""Abstract supertype for concrete scientific formulations."""
abstract type AbstractFormulation end

"""Smith light-limitation formulation."""
struct Smith <: AbstractFormulation end

"""Geider light-response formulation.

`Light(Geider(); driver=:PAR)` uses a fixed chlorophyll-to-carbon ratio.
`Photoacclimation(Geider(); driver=:PAR)` evolves chlorophyll alongside carbon.
"""
struct Geider <: AbstractFormulation end

"""Saturating-exponential light limitation, ``1 - exp(-I / K_I)``."""
struct ExponentialSaturation <: AbstractFormulation end

"""Monod saturation formulation, ``x / (K + x)``."""
struct Monod <: AbstractFormulation end

"""Monod resource limitation multiplied by exponential inhibition."""
struct InhibitedMonod <: AbstractFormulation end

"""Uptake from `N` alternative pools of one element.

Define a subtype and implement [`source_weights`](@ref Agate.Processes.source_weights).
Growth uses the sum of the contributions, capped at one, as the nutrient response.
Each pool supplies its fraction of the uncapped sum. Zero supply gives zero
limitation factor and zero withdrawals.
"""
abstract type MultiSourceUptake{N} <: AbstractFormulation end

"""Ammonium uptake with exponential inhibition of shared nitrite and nitrate uptake.

Supply pools in ammonium, nitrite, nitrate order. Bind `ammonium_half_saturation`
and `oxidised_half_saturation` per plankton class and `inhibition` as a scalar.
"""
struct InhibitedNitrogenUptake <: MultiSourceUptake{3} end

"""Parker (1993) hyperbolically inhibited Monod nutrient limitation,
``R / (K_R + R) * K_I / (K_I + I)``.

When paired with `Monod()` uptake of the inhibitor, binding both responses to
one inhibitor half-saturation ``K_I`` bounds their sum by one for nonnegative
concentrations. Both half-saturations must be strictly positive.
"""
struct Parker1993 <: AbstractFormulation end

"""Normalized Droop cellular-quota growth-limitation formulation."""
struct NormalizedDroop <: AbstractFormulation end

"""Monod nutrient-uptake formulation regulated by cellular quota capacity."""
struct QuotaRegulatedMonod <: AbstractFormulation end

"""Liebig minimum response-combination formulation."""
struct Liebig <: AbstractFormulation end

"""Differentiable Frank t-norm nutrient-combination formulation."""
struct FrankTNorm <: AbstractFormulation end

"""Q10 temperature-response formulation.

`Q10()` has one scalar `q10` coefficient, which may be shared across different processes.
`Q10(:plankton)` or `Q10(:consumer)` instead indexes `q10` by the corresponding
process participant. `reference_temperature` is scalar in both cases.
"""
struct Q10{Axis} <: AbstractFormulation end
Q10() = Q10{nothing}()
Q10(axis::Symbol) = Q10{axis}()

"""Growth formulation with a base maximum rate and optional multiplicative factors."""
struct FactorizedGrowth <: AbstractFormulation end

"""
    Photoacclimation(formulation; driver, effective_driver=driver, chlorophyll_state=:chlorophyll)

Use `Growth(Photoacclimation(Geider(); driver=:PAR); ...)` to couple carbon production
to a non-elemental chlorophyll state. Growth factors scale `maximum_rate` before
light limitation. Only carbon production draws on growth resources. Pigment synthesis
uses gross growth before any optional routing to products.

`driver` supplies total irradiance. Set `effective_driver` for separate absorption-weighted
irradiance. Geider uses the current chlorophyll-to-carbon ratio for photosynthesis.
Chlorophyll relaxes towards its target even at or below the total light cutoff
`minimum_par`. Bind `alpha` (chlorophyll-specific slope), `minimum_chlorophyll_ratio`,
`maximum_chlorophyll_ratio` and `acclimation_rate` per class, and `minimum_par` as a scalar.

For a new law, see [`photoacclimation_rates`](@ref Agate.Processes.photoacclimation_rates).
"""
struct Photoacclimation{F<:AbstractFormulation} <: AbstractFormulation
    formulation::F
    driver::Symbol
    effective_driver::Symbol
    chlorophyll_state::Symbol
end

function Photoacclimation(
    formulation::AbstractFormulation;
    driver::Symbol,
    effective_driver::Symbol=driver,
    chlorophyll_state::Symbol=:chlorophyll,
)
    return Photoacclimation(formulation, driver, effective_driver, chlorophyll_state)
end

"""Abstract supertype for named multiplicative process-rate factors."""
abstract type AbstractFactor end

"""Living-prey grazing with one consumer-level ingestion capacity shared across prey.

`switching_exponent=1` allocates grazing proportionally to palatable prey biomass, while larger
positive integer exponents increasingly favor abundant palatable prey. `palatability` is a
nonnegative interaction weight, not a probability.
"""
struct PreferentialGrazing{T<:Integer} <: AbstractFormulation
    switching_exponent::T
    function PreferentialGrazing(switching_exponent::T) where {T<:Integer}
        switching_exponent isa Bool &&
            throw(ArgumentError("`switching_exponent` must be a positive integer"))
        switching_exponent > zero(switching_exponent) ||
            throw(ArgumentError("`switching_exponent` must be a positive integer"))
        return new{T}(switching_exponent)
    end
end

function PreferentialGrazing(; switching_exponent=1)
    switching_exponent isa Integer ||
        throw(ArgumentError("`switching_exponent` must be a positive integer"))
    return PreferentialGrazing(switching_exponent)
end

"""Ivlev saturating grazing with one consumer-level ingestion capacity.

For one prey with biomass ``P`` and consumer biomass ``Z``, ingestion is
``g_{\\max} Z (1 - \\exp(-\\lambda P))``, where ``\\lambda`` is the
nonnegative `ivlev_coefficient` (inverse prey concentration). For multiple
prey, the response saturates in total palatable biomass, and ingestion is
allocated in proportion to palatable prey abundance. `palatability` is a
nonnegative interaction weight.

This form is used in the NPZ model of [Franks et al. (1986)](https://doi.org/10.1007/BF00397577).
"""
struct IvlevGrazing <: AbstractFormulation end

"""Linear grazing with prey consumption proportional to prey and consumer biomass.

The `rate` parameter is consumer-indexed and has inverse-concentration inverse-time units.
`palatability` scales individual consumer-resource links.
"""
struct LinearGrazing <: AbstractFormulation end

"""Heterotrophic consumption of substitutable substrates with shared consumer
capacity. For substrate ``i``, define weighted availability ``a_i``:

```math
\\begin{aligned}
a_i &= \\frac{w_iS_i}{K_i}, \\\\
U_i &= u_{\\max}Z\\,\\frac{a_i}{1 + \\sum_j a_j}.
\\end{aligned}
```

``Z`` is consumer biomass, ``S_i`` is substrate concentration, ``w_i`` is
substrate preference, and ``K_i`` is the half-saturation parameter.
`maximum_rate` (``u_{\\max}``) is one uptake capacity shared by all substrates.
`half_saturation` and `substrate_preference` are consumer-resource properties.
The half-saturation constants ``K_i`` must be strictly positive.
"""
struct HeterotrophicConsumption <: AbstractFormulation end

"""Linear plankton-mortality formulation."""
struct LinearMortality <: AbstractFormulation end

"""Quadratic plankton-mortality formulation.

For each plankton state inventory ``B_i``, the loss is

```math
L_i = q B_{\\mathrm{ref}} B_i.
```

``B_{\\mathrm{ref}}`` is the plankton's reference-state biomass and ``q`` is
its quadratic mortality coefficient.
"""
struct QuadraticMortality <: AbstractFormulation end

"""Linear source-to-destination remineralization formulation."""
struct LinearRemineralization <: AbstractFormulation end

# Shared authoring canonicalizers

function _canonical_bindings(bindings::NamedTuple)
    names = sort!(collect(keys(bindings)); by=String)
    names_tuple = Tuple(names)
    binding_values = Tuple(
        begin
            value = getproperty(bindings, name)
            if value isa Symbol
                value
            elseif value isa NamedTuple
                all(entry -> entry isa Symbol, values(value)) || throw(
                    ArgumentError(
                        "binding map for :$name must map qualifier values to parameter Symbols",
                    ),
                )
                qualifier_names = sort!(collect(keys(value)); by=String)
                qualifier_names_tuple = Tuple(qualifier_names)
                qualifier_values = Tuple(getproperty(value, key) for key in qualifier_names)
                NamedTuple{qualifier_names_tuple}(qualifier_values)
            else
                throw(
                    ArgumentError(
                        "binding :$name must be a parameter Symbol or one-level qualifier NamedTuple",
                    ),
                )
            end
        end for name in names
    )
    return NamedTuple{names_tuple}(binding_values)
end

"""Return setup-only authored model-parameter bindings for one node declaring requirements."""
function authored_parameter_bindings end

function _canonical_participants(role::Symbol, values)
    values isa Symbol && (values = (values,))
    values isa Tuple ||
        throw(ArgumentError("participant `$role` must be a Symbol or tuple"))
    isempty(values) && throw(ArgumentError("participant `$role` cannot be empty"))
    all(value -> value isa Symbol, values) ||
        throw(ArgumentError("participant `$role` must contain only Symbols"))
    allunique(values) ||
        throw(ArgumentError("participant `$role` must not contain duplicates"))
    return values
end

"""Light-dependent multiplicative Growth factor.

Accepts any `AbstractFormulation` with `parameter_requirements` and `factor_value` methods.
`driver` identifies the environmental irradiance field; `bindings` maps formulation
requirements to model parameters. Smith and Geider also read the enclosing Growth rate scale.
"""
struct Light{Formulation<:AbstractFormulation} <: AbstractFactor
    formulation::Formulation
    driver::Symbol
    bindings::NamedTuple
end

function Light(
    formulation::AbstractFormulation; driver::Symbol, bindings::NamedTuple=NamedTuple()
)
    formulation isa Photoacclimation && throw(
        ArgumentError("pass Photoacclimation directly to Growth, without a Light factor"),
    )
    return Light(formulation, driver, _canonical_bindings(bindings))
end

authored_parameter_bindings(factor::Light) = factor.bindings

"""Multiplicative nutrient-rate factor for one element.

Use `resource=:NO3` for one pool. For a `MultiSourceUptake` law, pass an ordered
tuple such as `resources=(:NH4, :NO2, :NO3)`. Supply the same tuple under the
element in `Growth.additional_resources` to route one demand across the pools.
Use that response directly in `Growth` or inside its `NutrientLimitation` factor.
"""
struct NutrientResponse{
    Formulation<:Union{Monod,InhibitedMonod,Parker1993,MultiSourceUptake},Inhibitor
} <: AbstractFactor
    formulation::Formulation
    resource::Union{Symbol,Tuple{Vararg{Symbol}}}
    inhibitor::Inhibitor
    bindings::NamedTuple

    function NutrientResponse{F,I}(
        formulation, resource::Symbol, inhibitor, bindings
    ) where {F<:Union{Monod,InhibitedMonod,Parker1993},I}
        return new{F,I}(formulation, resource, inhibitor, bindings)
    end

    function NutrientResponse{F,Nothing}(
        formulation::F, resources::Tuple, ::Nothing, bindings
    ) where {N,F<:MultiSourceUptake{N}}
        pools = _canonical_participants(:resources, resources)
        length(pools) == N ||
            throw(ArgumentError("$(typeof(formulation)) requires $N resource pools"))
        return new{F,Nothing}(formulation, pools, nothing, bindings)
    end
end

function NutrientResponse(
    formulation::F, resource, inhibitor::I, bindings::NamedTuple
) where {F,I}
    return NutrientResponse{F,I}(formulation, resource, inhibitor, bindings)
end

function NutrientResponse(
    formulation::MultiSourceUptake; resources::Tuple, bindings::NamedTuple=NamedTuple()
)
    return NutrientResponse(formulation, resources, nothing, _canonical_bindings(bindings))
end

function NutrientResponse(
    formulation::Monod; resource::Symbol, bindings::NamedTuple=NamedTuple()
)
    return NutrientResponse(formulation, resource, nothing, _canonical_bindings(bindings))
end

function NutrientResponse(
    formulation::Union{InhibitedMonod,Parker1993};
    resource::Symbol,
    inhibitor::Symbol,
    bindings::NamedTuple=NamedTuple(),
)
    return NutrientResponse(formulation, resource, inhibitor, _canonical_bindings(bindings))
end

authored_parameter_bindings(factor::NutrientResponse) = factor.bindings

"""Cellular-quota response used by quota-limited growth.

`variable_state` identifies the internal inventory whose quota varies relative to the
Growth plankton's intrinsic reference state.
"""
struct QuotaResponse{Formulation<:NormalizedDroop} <: AbstractFactor
    formulation::Formulation
    variable_state::Symbol
    bindings::NamedTuple
end

function QuotaResponse(
    formulation::NormalizedDroop; variable_state::Symbol, bindings::NamedTuple=NamedTuple()
)
    return QuotaResponse(formulation, variable_state, _canonical_bindings(bindings))
end

authored_parameter_bindings(factor::QuotaResponse) = factor.bindings

"""Temperature-dependent multiplicative process-rate factor.

Accepts any `AbstractFormulation` with `parameter_requirements` and `factor_value` methods.
By default temperature is read from an external driver named `:temperature`. Pass `component`
instead to read a scalar model component such as an Oceananigans temperature tracer.
"""
struct Temperature{Formulation<:AbstractFormulation,Driver,Component} <: AbstractFactor
    formulation::Formulation
    driver::Driver
    component::Component
    bindings::NamedTuple
end

function Temperature(
    formulation::AbstractFormulation;
    driver::Union{Nothing,Symbol}=nothing,
    component::Union{Nothing,Symbol}=nothing,
    bindings::NamedTuple=NamedTuple(),
)
    isnothing(driver) ||
        isnothing(component) ||
        throw(ArgumentError("Temperature accepts either `driver` or `component`, not both"))
    isnothing(driver) && isnothing(component) && (driver = :temperature)
    return Temperature(formulation, driver, component, _canonical_bindings(bindings))
end

authored_parameter_bindings(factor::Temperature) = factor.bindings

function _canonical_namedtuple(values::NamedTuple)
    names = sort!(collect(keys(values)); by=String)
    return NamedTuple{Tuple(names)}(Tuple(getproperty(values, name) for name in names))
end

"""Multi-response nutrient factor with formulation-owned response composition.

External `NutrientResponse` subfactors read environmental resource Pools, while internal
`QuotaResponse` subfactors read prognostic cellular states. Each `responses` key is the Element
identity represented by that response (for example, `nitrogen=...`). External and internal
responses can be combined in one factor. The process owns the material transfer.
For alternative pools, `Growth` also uses the response to partition the demand.
"""
struct NutrientLimitation{Formulation<:Union{Liebig,FrankTNorm},Responses<:NamedTuple} <:
       AbstractFactor
    formulation::Formulation
    responses::Responses
    bindings::NamedTuple

    function NutrientLimitation(
        formulation::Formulation, responses::Responses, bindings::NamedTuple
    ) where {Formulation<:Union{Liebig,FrankTNorm},Responses<:NamedTuple}
        isempty(responses) && throw(ArgumentError("nutrient `responses` cannot be empty"))
        all(
            response -> response isa Union{NutrientResponse,QuotaResponse},
            values(responses),
        ) || throw(
            ArgumentError(
                "nutrient `responses` values must be NutrientResponse or QuotaResponse factors",
            ),
        )
        return new{Formulation,Responses}(formulation, responses, bindings)
    end
end

function NutrientLimitation(
    formulation::Union{Liebig,FrankTNorm};
    responses::NamedTuple,
    bindings::NamedTuple=NamedTuple(),
)
    return NutrientLimitation(
        formulation, _canonical_namedtuple(responses), _canonical_bindings(bindings)
    )
end

authored_parameter_bindings(factor::NutrientLimitation) = factor.bindings

abstract type AbstractFactorInput end

"""External driver read required by one scientific factor."""
struct FactorDriver <: AbstractFactorInput
    identity::Symbol
end

"""Scalar model-component read required by one scientific factor."""
struct FactorComponent <: AbstractFactorInput
    component::Symbol
end

"""Setup-only read of one prognostic state from the factor's current logical plankton.

`reference.plankton` must match the logical plankton at the realized `:plankton` axis position.
"""
struct FactorPlanktonState <: AbstractFactorInput
    reference::PlanktonStateRef
end

"""Read one unqualified parameter requirement from the enclosing scientific process.

The process binds the local requirement to a model parameter. Compilation resolves
its participant indices. For example,
`FactorProcessRequirement(:maximum_rate)` reads the current Growth rate scale.
"""
struct FactorProcessRequirement <: AbstractFactorInput
    requirement_name::Symbol
end

"""Return the ordered semantic inputs passed to `factor_value`.

Inputs are evaluated in declaration order, followed by the single tuple of nested
`factor_subfactors` (if present) and then factor-owned `parameter_requirements` in schema order.
"""
factor_inputs(::AbstractFactor) = ()
factor_inputs(factor::Light) = (FactorDriver(factor.driver),)
function factor_inputs(factor::Light{<:Union{Smith,Geider}})
    return (FactorDriver(factor.driver), FactorProcessRequirement(:maximum_rate))
end
function factor_inputs(factor::Temperature)
    return if isnothing(factor.component)
        (FactorDriver(factor.driver),)
    else
        (FactorComponent(factor.component),)
    end
end
factor_inputs(factor::NutrientResponse{<:Monod}) = (FactorComponent(factor.resource),)
function factor_inputs(factor::NutrientResponse{<:MultiSourceUptake})
    return map(FactorComponent, factor.resource)
end
function factor_inputs(factor::NutrientResponse{<:Union{InhibitedMonod,Parker1993}})
    return (FactorComponent(factor.resource), FactorComponent(factor.inhibitor))
end
factor_inputs(::QuotaResponse) = ()

"""Return the named factors contained in a composite factor."""
factor_subfactors(::AbstractFactor) = NamedTuple()
factor_subfactors(factor::NutrientLimitation) = factor.responses

factor_subfactor_path(path::Tuple, ::AbstractFactor, name::Symbol) = (path..., name)
function factor_subfactor_path(path::Tuple, ::NutrientLimitation, name::Symbol)
    return (path..., :responses, name)
end
