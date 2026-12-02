"""Diagnostic helpers for constructed Agate models."""
module Diagnostics

import Oceananigans: time_step!
using Oceananigans.Biogeochemistry:
    required_biogeochemical_tracers, required_biogeochemical_auxiliary_fields
using ..Compilation:
    RateOp, FluxTerm, Weight, operand_values, apply_rate_factors, _sum_fluxes
using ..Processes: specific_rate_roles, process_specific_rate
using ..Processes: Growth, Grazing, Mortality, Consumption, NutrientUptake, Remineralization
using ..Runtime: ode_auxiliary_source, ode_auxiliary_values

export box_model_budget
export box_model_mass_balance
export diagnostic_catalogue, process_diagnostics
export Growth, Grazing, Mortality, Consumption, NutrientUptake, Remineralization

include("box_model.jl")
include("process_diagnostics.jl")

end # module
