"""Scientific process authoring and setup-time validation and canonicalization."""
module Processes

import SciMLBase

using ..Components:
    Plankton,
    Pool,
    PlanktonStateRef,
    ModelLayout,
    element,
    state_element,
    states,
    reference_state,
    composition,
    component_entities
using ..ModelFamilies: AbstractModelFamily, component_definitions, process_definitions
using ..Parameters: Parameter, ConstructionParameter, DerivedDefault, parameter_definitions
using ..Library.Chemistry: free_metal_concentration, particle_scavenging
using ..Library.Mortality: linear_loss
using ..Library.Predation:
    linear_predation_loss,
    ivlev_predation_loss,
    _ivlev_saturation_ratio,
    proportional_predation_loss,
    switching_predation_loss
using ..Library.Light:
    exponential_light_limitation,
    geider_light_response,
    geider_target_chlorophyll_ratio,
    geider_chlorophyll_synthesis,
    linear_light_inhibition,
    linear_light_saturation,
    smith_light_limitation
using ..Library.Nutrients:
    frank_tnorm,
    wroblewski1977_limitation,
    liebig_minimum,
    linear_uptake,
    monod_limitation,
    normalized_droop_limitation,
    parker1993_limitation,
    quota_uptake_regulation
using ..Library.Temperature: q10_temperature_factor, exponential_temperature_factor
using ..Library.Remineralization: linear_remineralization

export AbstractProcess, AbstractFormulation, AbstractFactor
export Smith,
    Geider,
    ExponentialSaturation,
    LinearInhibition,
    LinearSaturation,
    Monod,
    Wroblewski1977,
    MultiSourceUptake,
    CappedSum,
    Parker1993,
    NormalizedDroop,
    QuotaRegulatedMonod,
    Liebig,
    FrankTNorm,
    Q10,
    Exponential
export Linear, Quadratic, PreferentialGrazing, IvlevGrazing, HeterotrophicConsumption
export Light, NutrientLimitation, Temperature, Threshold
export Growth, GrowthRateLimit, ExternalSource, Photoacclimation, FluxCoupling
export NutrientResponse, QuotaResponse, NutrientUptake
export Consumption, Grazing, Mortality, Products, CoupledProduct, Remineralization
export Loss, ParticleScavenging
export ModelDefinition, CanonicalProcess
export ParameterRequirement, FactorProcessRequirement
export process_id, formulation, factors
export authored_parameter_bindings
export participants
export parameter_requirements, parameter_order_constraints

include("factor_vocabulary.jl")
include("process_declarations.jl")
include("parameter_schema.jl")
include("rates.jl")
include("specific_rates.jl")
include("validation.jl")
include("canonical_bindings.jl")
include("canonical_semantics.jl")
include("canonicalization.jl")
include("parameter_plan.jl")
include("parameter_validation.jl")

end # module Processes
