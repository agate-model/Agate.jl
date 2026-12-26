"""Setup-time process-flux realization and static tendency compilation."""
module Compilation

using ..Runtime: parameter_at

using ..Components:
    ModelLayout,
    PlanktonStateRef,
    component_entities,
    component_tracers,
    state_tracer,
    state_tracers
using ..Processes:
    AbstractFactor,
    Growth,
    FactorizedGrowth,
    Photoacclimation,
    PhotoacclimationRate,
    SourceShare,
    parameter_requirements,
    QuotaResponse,
    NutrientLimitation,
    Consumption,
    Mortality,
    Loss,
    StateAdjustment,
    adjusted_value,
    participants,
    Remineralization,
    NutrientUptake,
    FactorDriver,
    FactorComponent,
    FactorPlanktonState,
    FactorProcessRequirement,
    factor_inputs,
    factor_subfactors,
    HeterotrophicConsumption,
    CanonicalProcess,
    process_id,
    GrazingFormulation,
    PreferentialGrazing,
    IvlevGrazing,
    LinearGrazing,
    Products,
    CoupledProduct,
    _product_pool,
    CanonicalModelDefinition,
    formulation,
    factors,
    factor_value,
    ParameterBinding,
    ParameterPlan,
    parameter_storage_indices,
    process_products,
    process_rate

include("runtime_ir.jl")
include("fluxes.jl")
include("box_tracers.jl")
include("factors.jl")
include("products.jl")
include("mortality.jl")
include("growth.jl")
include("nutrient_uptake.jl")
include("consumption.jl")
include("loss.jl")
include("remineralization.jl")

end # module Compilation
