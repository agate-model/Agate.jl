"""Diagnostic helpers for constructed Agate models."""
module Diagnostics

import Oceananigans: time_step!
using Oceananigans.Biogeochemistry:
    required_biogeochemical_tracers, required_biogeochemical_auxiliary_fields
using ..Compilation:
    RateOp,
    Weight,
    flux_groups,
    add_flux!,
    grouped_terms,
    operand_values,
    apply_rate_factors,
    _sum_fluxes,
    compiled_subfactors,
    growth_factors
using ..Processes:
    specific_rate_roles, process_specific_rate, AbstractFactor, factor_subfactors
using ..Processes:
    Photoacclimation,
    Growth,
    Grazing,
    Mortality,
    Consumption,
    NutrientUptake,
    Loss,
    Remineralization
using ..Processes:
    CappedSum, Light, NutrientLimitation, Temperature, NutrientResponse, QuotaResponse
using ..Construction: AgateBGC
using ..Integrations: NPDPlankton
using ..Runtime: ParameterizedBGC, ode_auxiliary_source, ode_auxiliary_values
using ..Introspection: _rate_specs_by_process, _process_matches

export box_model_budget
export box_model_mass_balance
export biogeochemical_diagnostics, biogeochemical_fields, diagnostic_terms, process_terms
export NPP, Photosynthesis, Respiration, GrazingGain, GrazingLoss, MortalityLoss
export HeterotrophicProduction, GrowthRelease, Biosynthesis, Tendency
export Light, NutrientLimitation, Temperature, NutrientResponse, QuotaResponse
export Growth, Grazing, Mortality, Consumption, NutrientUptake, Loss, Remineralization

include("box_model.jl")
include("process_diagnostics.jl")
include("biogeochemical_diagnostics.jl")
include("diagnostic_rates.jl")
include("biogeochemical_fields.jl")

end # module
