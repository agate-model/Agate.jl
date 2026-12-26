# Parameter requirements for formulations and product mappings

"""Optional qualifier for a local parameter requirement."""
struct Qualifier
    axis::Symbol
    value::Symbol
end

"""Declare a parameter required by a formulation or product mapping.

Zero, one, or two declared axes imply scalar, vector, or
matrix values respectively. `qualify` identifies repeated semantic instances without
changing storage dimensionality. `domain` owns the formulation's numeric validity contract.
For a scalar requirement, a qualifier that is also a process participant role provides ecological
applicability without becoming a storage axis.
"""
struct ParameterRequirement{Axes<:Tuple}
    name::Symbol
    axes::Axes
    qualify::Union{Nothing,Symbol}
    domain::Symbol
end

function ParameterRequirement(
    name::Symbol,
    axes::Tuple=();
    qualify::Union{Nothing,Symbol}=nothing,
    domain::Symbol=:finite,
)
    length(axes) <= 2 ||
        throw(ArgumentError("parameter requirement axes support at most two dimensions"))
    all(axis -> axis isa Symbol, axes) ||
        throw(ArgumentError("parameter requirement axes must contain only Symbols"))
    allunique(axes) || throw(ArgumentError("parameter requirement axes must be unique"))
    domain in (:finite, :nonnegative, :positive, :unit_interval) || throw(
        ArgumentError(
            "parameter requirement domain must be :finite, :nonnegative, :positive, or :unit_interval",
        ),
    )
    return ParameterRequirement(name, axes, qualify, domain)
end

"""Return local parameter requirements in declaration order.

Query the process or factor to include requirements selected by its configuration.
Nested factors, rate limits and products declare their own requirements.
"""
parameter_requirements(::AbstractFormulation) = ()
function parameter_requirements(node::Union{AbstractProcess,AbstractFactor,GrowthRateLimit})
    return parameter_requirements(formulation(node))
end

"""Declare ordering constraints between local requirements as `lower => upper` pairs.

The two requirements must resolve to the same realized one-dimensional participant axis.
"""
parameter_order_constraints(::AbstractFormulation) = ()
function parameter_order_constraints(
    node::Union{AbstractProcess,AbstractFactor,GrowthRateLimit}
)
    return parameter_order_constraints(formulation(node))
end
function parameter_order_constraints(::Union{NormalizedDroop,QuotaRegulatedMonod})
    return (:minimum_quota => :maximum_quota,)
end
function parameter_requirements(::FactorizedGrowth)
    return (ParameterRequirement(:maximum_rate, (:plankton,); domain=:nonnegative),)
end
function parameter_requirements(::LinearGrowthLimit)
    return (
        ParameterRequirement(:uptake_coefficient; domain=:nonnegative),
        ParameterRequirement(:resource_yield, (:plankton,); domain=:positive),
    )
end
function parameter_requirements(::Photoacclimation{Geider})
    return (
        ParameterRequirement(:alpha, (:plankton,); domain=:nonnegative),
        ParameterRequirement(:minimum_chlorophyll_ratio, (:plankton,); domain=:nonnegative),
        ParameterRequirement(:maximum_chlorophyll_ratio, (:plankton,); domain=:positive),
        ParameterRequirement(:acclimation_rate, (:plankton,); domain=:nonnegative),
        ParameterRequirement(:minimum_par; domain=:nonnegative),
    )
end
function parameter_order_constraints(::Photoacclimation{Geider})
    return (:minimum_chlorophyll_ratio => :maximum_chlorophyll_ratio,)
end
function parameter_requirements(process::Growth)
    requirements = parameter_requirements(FactorizedGrowth())
    if formulation(process) isa Photoacclimation
        requirements = (requirements..., parameter_requirements(formulation(process))...)
    end
    isnothing(process.products) && return requirements
    return (
        requirements...,
        ParameterRequirement(:product_fraction, (:plankton,); domain=:unit_interval),
    )
end
function parameter_requirements(::Smith)
    return (ParameterRequirement(:alpha, (:plankton,); domain=:nonnegative),)
end
function parameter_requirements(::Geider)
    return (
        ParameterRequirement(:alpha, (:plankton,); domain=:nonnegative),
        ParameterRequirement(
            :chlorophyll_to_carbon_ratio, (:plankton,); domain=:nonnegative
        ),
    )
end
function parameter_requirements(::ExponentialSaturation)
    return (ParameterRequirement(:light_scale, (:plankton,); domain=:positive),)
end
function parameter_requirements(::LinearInhibition)
    return (ParameterRequirement(:light_threshold; domain=:nonnegative),)
end
function parameter_requirements(::LinearSaturation)
    return (ParameterRequirement(:light_threshold; domain=:positive),)
end
function _saturation_requirements(::Monod, domain)
    return (ParameterRequirement(:half_saturation, (:plankton,); domain),)
end
function _saturation_requirements(::Wroblewski1977, domain)
    return (
        ParameterRequirement(:half_saturation, (:plankton,); domain),
        ParameterRequirement(:inhibition; domain=:nonnegative),
    )
end
function parameter_requirements(law::Union{Monod,Wroblewski1977})
    return _saturation_requirements(law, :nonnegative)
end
parameter_requirements(::CappedSum) = ()
parameter_requirements(group::SourceGroup) = parameter_requirements(group.law)
parameter_order_constraints(group::SourceGroup) = parameter_order_constraints(group.law)
function parameter_requirements(
    group::SourceGroup{N,<:Union{Monod,Wroblewski1977}}
) where {N}
    return _saturation_requirements(group.law, :positive)
end
function parameter_requirements(::Parker1993)
    return (
        ParameterRequirement(:half_saturation, (:plankton,); domain=:positive),
        ParameterRequirement(:inhibitor_half_saturation, (:plankton,); domain=:positive),
    )
end
function parameter_requirements(::NormalizedDroop)
    return (
        ParameterRequirement(:minimum_quota, (:plankton,); domain=:positive),
        ParameterRequirement(:maximum_quota, (:plankton,); domain=:positive),
    )
end
function parameter_requirements(::QuotaRegulatedMonod)
    return (
        ParameterRequirement(:maximum_rate, (:plankton,); domain=:nonnegative),
        ParameterRequirement(:half_saturation, (:plankton,); domain=:nonnegative),
        ParameterRequirement(:minimum_quota, (:plankton,); domain=:positive),
        ParameterRequirement(:maximum_quota, (:plankton,); domain=:positive),
        ParameterRequirement(:hill, (:plankton,); domain=:positive),
    )
end
parameter_requirements(::Liebig) = ()
parameter_requirements(::FrankTNorm) = (ParameterRequirement(:sharpness; domain=:positive),)
function parameter_requirements(::Q10{nothing})
    return (
        ParameterRequirement(:q10; domain=:positive),
        ParameterRequirement(:reference_temperature),
    )
end
function parameter_requirements(::Q10{Axis}) where {Axis}
    return (
        ParameterRequirement(:q10, (Axis,); domain=:positive),
        ParameterRequirement(:reference_temperature),
    )
end
function parameter_requirements(::PreferentialGrazing)
    return (
        ParameterRequirement(:maximum_rate, (:consumer,); domain=:nonnegative),
        ParameterRequirement(:half_saturation, (:consumer,); domain=:nonnegative),
        ParameterRequirement(:palatability, (:consumer, :resource); domain=:nonnegative),
        ParameterRequirement(:assimilation, (:consumer, :resource); domain=:unit_interval),
    )
end
function parameter_requirements(process::Consumption{<:PreferentialGrazing})
    requirements = parameter_requirements(formulation(process))
    hasproperty(process.bindings, :minimum_prey) || return requirements
    return (
        requirements...,
        ParameterRequirement(:minimum_prey, (:consumer,); domain=:nonnegative),
    )
end
function parameter_requirements(::IvlevGrazing)
    return (
        ParameterRequirement(:maximum_rate, (:consumer,); domain=:nonnegative),
        ParameterRequirement(:ivlev_coefficient, (:consumer,); domain=:nonnegative),
        ParameterRequirement(:palatability, (:consumer, :resource); domain=:nonnegative),
        ParameterRequirement(:assimilation, (:consumer, :resource); domain=:unit_interval),
    )
end
function parameter_requirements(::LinearGrazing)
    return (
        ParameterRequirement(:rate, (:consumer,); domain=:nonnegative),
        ParameterRequirement(:palatability, (:consumer, :resource); domain=:nonnegative),
        ParameterRequirement(:assimilation, (:consumer, :resource); domain=:unit_interval),
    )
end
function parameter_requirements(::HeterotrophicConsumption)
    return (
        ParameterRequirement(:maximum_rate, (:consumer,); domain=:nonnegative),
        ParameterRequirement(:half_saturation, (:consumer, :resource); domain=:positive),
        ParameterRequirement(
            :substrate_preference, (:consumer, :resource); domain=:nonnegative
        ),
        ParameterRequirement(:assimilation, (:consumer, :resource); domain=:unit_interval),
    )
end
function parameter_requirements(::BuiltinMortality)
    return (
        ParameterRequirement(:rate, (:plankton,); qualify=:plankton, domain=:nonnegative),
    )
end
function parameter_requirements(process::Mortality{<:BuiltinMortality})
    requirements = parameter_requirements(formulation(process))
    hasproperty(process.bindings, :minimum_biomass) || return requirements
    return (
        requirements...,
        ParameterRequirement(
            :minimum_biomass, (:plankton,); qualify=:plankton, domain=:nonnegative
        ),
    )
end
parameter_requirements(::LinearLoss) = (ParameterRequirement(:rate; domain=:nonnegative),)
function _metal_binding_requirements()
    return (
        ParameterRequirement(:ligand_concentration; domain=:nonnegative),
        ParameterRequirement(:stability_constant; domain=:nonnegative),
    )
end
_free_metal_limit() = ParameterRequirement(:maximum_free_concentration; domain=:nonnegative)
function parameter_requirements(::FreeMetalCap)
    return (_metal_binding_requirements()..., _free_metal_limit())
end
function parameter_requirements(::ParticleScavenging)
    return (
        ParameterRequirement(:rate; domain=:nonnegative),
        ParameterRequirement(:exponent; domain=:positive),
        _metal_binding_requirements()...,
    )
end
function parameter_requirements(process::Loss{ParticleScavenging})
    requirements = parameter_requirements(formulation(process))
    hasproperty(process.bindings, :maximum_free_concentration) || return requirements
    return (requirements..., _free_metal_limit())
end
function parameter_requirements(::LinearRemineralization)
    return (ParameterRequirement(:rate; qualify=:source, domain=:nonnegative),)
end
function parameter_requirements(target::CoupledProduct)
    return map(keys(authored_parameter_bindings(target))) do name
        return ParameterRequirement(
            name; domain=name === :fraction ? :unit_interval : :nonnegative
        )
    end
end
function _product_fraction_requirement(products::Products, product::Symbol)
    axis = get(products.fraction_axes, product, nothing)
    axes = isnothing(axis) ? () : (axis,)
    return ParameterRequirement(:fraction, axes; qualify=:product, domain=:unit_interval)
end

function parameter_requirements(products::Products)
    requirements = map(keys(products.fractions)) do product
        return _product_fraction_requirement(products, product)
    end
    return Tuple(unique(requirements))
end

"""Resolved setup-time mapping from one local parameter requirement to model storage.

`axes` is the authoritative semantic axis signature supplied by the formulation schema, while
`axis_components` records the already-resolved participant components that determine realized
ecological applicability.
"""
struct ParameterBinding{Axes,AxisComponents}
    process::Symbol
    path::Tuple
    requirement_name::Symbol
    axes::Axes
    axis_components::AxisComponents
    parameter::Symbol
    domain::Symbol
end
