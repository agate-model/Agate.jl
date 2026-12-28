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

"""Linear light inhibition with a scalar `light_threshold`. Zero disables inhibition."""
struct LinearInhibition <: AbstractFormulation end

"""Linear light response reaching one at the positive scalar `light_threshold`."""
struct LinearSaturation <: AbstractFormulation end

"""Monod saturation formulation, ``x / (K + x)``."""
struct Monod <: AbstractFormulation end

"""Wroblewski (1977) Monod response with exponential inhibition."""
struct Wroblewski1977 <: AbstractFormulation end

"""Uptake from `N` alternative pools of one element.

Define a subtype and implement [`source_limitations`](@ref Agate.Processes.source_limitations).
Growth uses the sum of the contributions, capped at one, as the nutrient response.
Each pool supplies its fraction of the uncapped sum. Zero supply gives zero
limitation factor and zero withdrawals.
"""
abstract type MultiSourceUptake{N} <: AbstractFormulation end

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

"""
    CappedSum()

Combine alternative sources of one element in `NutrientLimitation`. Each named
`NutrientResponse` contributes one or more distinct pools. List all consumed
pools under the element in `Growth.additional_resources`. An inhibitor alone
does not contribute to uptake.

For uncapped contributions ``\\gamma_i`` and elemental demand ``D``, the limitation
``L`` and withdrawals ``U_i`` are

```math
S = \\sum_i \\gamma_i, \\qquad L = \\min(1,S), \\qquad
U_i = \\begin{cases}
D\\,\\gamma_i / S & S > 0, \\\\
0 & S = 0.
\\end{cases}
```

Built-in responses use nonnegative concentrations and positive half-saturations.

"""
struct CappedSum <: AbstractFormulation end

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

"""Exponential temperature response `exp(slope * (T - reference_temperature))`.

`Exponential()` uses a scalar `slope` in °C⁻¹. Pass a participant axis such as
`Exponential(:consumer)` for a slope per consumer. The reference temperature is scalar.
"""
struct Exponential{Axis} <: AbstractFormulation end
Exponential() = Exponential{nothing}()
Exponential(axis::Symbol) = Exponential{axis}()

const BuiltinTemperature{Axis} = Union{Q10{Axis},Exponential{Axis}}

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

An optional `minimum_prey` binding sets a nonnegative threshold per consumer,
in the units of `half_saturation`. Only total palatable biomass above the
threshold contributes to saturation. Prey shares use the full biomass.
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

"""
    Linear()

Select a linear rate law for the enclosing process.

- `Mortality` removes each inventory in proportion to its biomass.
- `Loss` removes material in proportion to the source pool concentration.
- `Remineralization` transfers material in proportion to each source concentration.
- `GrowthRateLimit` sets a ceiling proportional to nonnegative resource availability.
- `Consumption` applies a consumer-indexed `rate` to each prey link, multiplied by
  palatability, prey biomass and consumer biomass.

Query `parameter_requirements(process)` for the parameters of the selected law.
"""
struct Linear end

"""Select quadratic mortality.

For each plankton state inventory ``B_i``, the loss is
``q B_{\\mathrm{ref}} B_i``, where ``B_{\\mathrm{ref}}`` is the reference-state
biomass and ``q`` is the quadratic mortality coefficient.
"""
struct Quadratic end

struct LinearGrowthLimit <: AbstractFormulation end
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

struct LinearMortality <: AbstractFormulation end
struct QuadraticMortality <: AbstractFormulation end
const BuiltinMortality = Union{LinearMortality,QuadraticMortality}

struct LinearLoss <: AbstractFormulation end

"""Particle scavenging of the free metal in a dissolved pool.

`Loss(ParticleScavenging(); source=:metal, particles=:detritus)` reads the
particle pool without consuming it. By default the rate uses all free metal at
equilibrium. Add `bindings=(maximum_free_concentration=:limit,)` to cap the
concentration used in the flux. A zero limit disables scavenging. The limit
itself does not change the stored concentration.
"""
struct ParticleScavenging <: AbstractFormulation end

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

"""Light-dependent multiplicative process factor.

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

Use `resource=:NO3` for one pool. Within a `CappedSum`, `Wroblewski1977()`
also accepts `resources=(:NO2, :NO3)` to share a saturation denominator
across pools. Specify the inhibitor separately with `inhibitor`.

For a `MultiSourceUptake` law, pass `resources` in the order expected by the law.
Use that response directly in `Growth` or inside its `NutrientLimitation` factor.
"""
struct NutrientResponse{
    Formulation<:Union{Monod,Wroblewski1977,Parker1993,MultiSourceUptake},Inhibitor
} <: AbstractFactor
    formulation::Formulation
    resource::Union{Symbol,Tuple{Vararg{Symbol}}}
    inhibitor::Inhibitor
    bindings::NamedTuple

    function NutrientResponse{F,I}(
        formulation, resource::Symbol, inhibitor, bindings
    ) where {F<:Union{Monod,Wroblewski1977,Parker1993},I}
        return new{F,I}(formulation, resource, inhibitor, bindings)
    end

    function NutrientResponse{Wroblewski1977,Symbol}(
        formulation::Wroblewski1977, resources::Tuple, inhibitor::Symbol, bindings
    )
        pools = _canonical_participants(:resources, resources)
        return new{Wroblewski1977,Symbol}(formulation, pools, inhibitor, bindings)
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
    formulation::Wroblewski1977;
    resource::Union{Nothing,Symbol}=nothing,
    resources::Union{Nothing,Tuple}=nothing,
    inhibitor::Symbol,
    bindings::NamedTuple=NamedTuple(),
)
    isnothing(resource) == isnothing(resources) &&
        throw(ArgumentError("choose exactly one of `resource` and `resources`"))
    pools = isnothing(resource) ? resources : resource
    return NutrientResponse(formulation, pools, inhibitor, _canonical_bindings(bindings))
end

function NutrientResponse(
    formulation::Parker1993;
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

struct ThresholdComparison{Comparison} <: AbstractFormulation end

"""
    Threshold(comparison; any_of)

Multiply by one if any named pool meets its threshold and by zero otherwise.
Use `>`, `>=`, `<` or `<=`. Each entry in `any_of` binds a pool to a scalar
threshold parameter in that pool's units. Separate factors multiply, so all
of their conditions must hold. The switch is discontinuous at the threshold.

```julia
Threshold(>; any_of=(O2=:critical_oxygen,))
Threshold(>=; any_of=(O2=:critical_oxygen, NO3=:critical_nitrate))
```
"""
struct Threshold{Comparison} <: AbstractFactor
    formulation::ThresholdComparison{Comparison}
    any_of::NamedTuple

    function Threshold(comparison; any_of::NamedTuple)
        any(op -> comparison === op, (>, >=, <, <=)) ||
            throw(ArgumentError("threshold comparison must be >, >=, < or <="))
        !isempty(any_of) && all(value -> value isa Symbol, values(any_of)) ||
            throw(ArgumentError("any_of must bind one or more pools to parameter Symbols"))
        return new{comparison}(
            ThresholdComparison{comparison}(), _canonical_namedtuple(any_of)
        )
    end
end

authored_parameter_bindings(factor::Threshold) = factor.any_of

function _canonical_namedtuple(values::NamedTuple)
    names = sort!(collect(keys(values)); by=String)
    return NamedTuple{Tuple(names)}(Tuple(getproperty(values, name) for name in names))
end

"""Multi-response nutrient factor with formulation-owned response composition.

External `NutrientResponse` subfactors read environmental resource Pools, while internal
`QuotaResponse` subfactors read prognostic cellular states. Each `responses` key is the Element
identity represented by that response for `Liebig()` and `FrankTNorm()` (for example,
`nitrogen=...`). For an element with alternative pools, nest a
`NutrientLimitation(CappedSum(); responses=...)` under its element key.
Within `CappedSum()` the keys label source groups and `Growth` partitions the demand.
"""
struct NutrientLimitation{
    Formulation<:Union{Liebig,FrankTNorm,CappedSum},Responses<:NamedTuple
} <: AbstractFactor
    formulation::Formulation
    responses::Responses
    bindings::NamedTuple

    function NutrientLimitation(
        formulation::Formulation, responses::Responses, bindings::NamedTuple
    ) where {Formulation<:Union{Liebig,FrankTNorm,CappedSum},Responses<:NamedTuple}
        isempty(responses) && throw(ArgumentError("nutrient `responses` cannot be empty"))
        if formulation isa CappedSum
            all(r -> r isa NutrientResponse, values(responses)) ||
                throw(ArgumentError("CappedSum requires NutrientResponse factors"))
            _canonical_participants(:resources, _source_pools(responses))
        else
            all(r -> r isa ElementResponse, values(responses)) || throw(
                ArgumentError(
                    "expected NutrientResponse, QuotaResponse or a CappedSum nutrient limitation",
                ),
            )
        end
        return new{Formulation,Responses}(formulation, responses, bindings)
    end
end

function NutrientLimitation(
    formulation::Union{Liebig,FrankTNorm,CappedSum};
    responses::NamedTuple,
    bindings::NamedTuple=NamedTuple(),
)
    return NutrientLimitation(
        formulation, _canonical_namedtuple(responses), _canonical_bindings(bindings)
    )
end

authored_parameter_bindings(factor::NutrientLimitation) = factor.bindings

const ElementResponse = Union{NutrientResponse,QuotaResponse,NutrientLimitation{CappedSum}}
const MultiSourceFactor = Union{
    NutrientResponse{<:MultiSourceUptake},NutrientLimitation{CappedSum}
}

# Only consumed pools participate in routing. An inhibitor may also be a source
# in a different group, so collecting all factor inputs would count it twice.
_source_pools(response::NutrientResponse) = _resource_pools(response.resource)
function _source_pools(responses::NamedTuple)
    return Tuple(Iterators.flatten(map(_source_pools, values(responses))))
end
_source_pools(factor::NutrientLimitation{CappedSum}) = _source_pools(factor.responses)

# Preserve the response's inputs and bindings while requesting raw contributions
# instead of a scalar limitation. Only the law and pool count enter the rate.
struct SourceInputs{Response<:NutrientResponse} <: AbstractFactor
    response::Response
end

struct SourceGroup{N,Law} <: AbstractFormulation
    law::Law
end

function formulation(group::SourceInputs)
    response = group.response
    return SourceGroup{length(_source_pools(response)),typeof(response.formulation)}(
        response.formulation
    )
end
function authored_parameter_bindings(group::SourceInputs)
    return authored_parameter_bindings(group.response)
end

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
factor_inputs(factor::Threshold) = map(FactorComponent, keys(factor.any_of))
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
function factor_inputs(factor::NutrientResponse{<:Union{Wroblewski1977,Parker1993}})
    return (
        map(FactorComponent, _source_pools(factor))..., FactorComponent(factor.inhibitor)
    )
end
factor_inputs(group::SourceInputs) = factor_inputs(group.response)
factor_inputs(::QuotaResponse) = ()

"""Return the named factors contained in a composite factor."""
factor_subfactors(::AbstractFactor) = NamedTuple()
factor_subfactors(factor::NutrientLimitation) = factor.responses
function factor_subfactors(factor::NutrientLimitation{CappedSum})
    return map(SourceInputs, factor.responses)
end

factor_subfactor_path(path::Tuple, ::AbstractFactor, name::Symbol) = (path..., name)
function factor_subfactor_path(path::Tuple, ::NutrientLimitation, name::Symbol)
    return (path..., :responses, name)
end
