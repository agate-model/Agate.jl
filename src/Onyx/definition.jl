using ..ModelFamilies: AbstractModelFamily
using ..Components: Plankton, Pool
using ..Processes:
    Growth,
    Light,
    NutrientResponse,
    Consumption,
    Mortality,
    Products,
    Remineralization,
    Smith,
    Monod,
    PreferentialGrazing,
    LinearMortality,
    QuadraticMortality,
    LinearRemineralization

import ..ModelFamilies: component_definitions, process_definitions, plankton_roles
import ..Construction: family_id

"""Family for the size-structured Onyx model."""
struct OnyxFamily <: AbstractModelFamily end

family_id(::OnyxFamily) = :Onyx
plankton_roles(::OnyxFamily) = (phytoplankton=:P, zooplankton=:Z)

const DEFAULT_SIZE_STRUCTURE = (
    phytoplankton=(P=[2.0, 10.0],), zooplankton=(Z=[20.0, 100.0],)
)

const ONYX_COMPONENTS = (
    P=Plankton(;
        states=(nitrogen=:nitrogen,),
        reference_state=:nitrogen,
        size_structure=DEFAULT_SIZE_STRUCTURE.phytoplankton.P,
    ),
    Z=Plankton(;
        states=(nitrogen=:nitrogen,),
        reference_state=:nitrogen,
        size_structure=DEFAULT_SIZE_STRUCTURE.zooplankton.Z,
    ),
    N=Pool(:nitrogen),
    D=Pool(:nitrogen),
)

"""Canonical logical components for Onyx."""
component_definitions(::OnyxFamily) = ONYX_COMPONENTS

const ONYX_PROCESSES = (
    growth_P=Growth(;
        plankton=:P,
        reference_resource=:N,
        bindings=(maximum_rate=:maximum_growth_rate,),
        factors=(
            light=Light(Smith(); driver=:PAR),
            nutrients=NutrientResponse(
                Monod(); resource=:N, bindings=(half_saturation=:nutrient_half_saturation,)
            ),
        ),
    ),
    grazing_Z_on_P=Consumption(
        PreferentialGrazing();
        consumers=:Z,
        resources=:P,
        bindings=(
            maximum_rate=:maximum_predation_rate,
            half_saturation=:holling_half_saturation,
            palatability=:palatability_matrix,
            assimilation=:assimilation_matrix,
        ),
        unassimilated_products=:D,
    ),
    linear_mortality_P=Mortality(
        LinearMortality();
        plankton=:P,
        bindings=(rate=:linear_mortality,),
        products=Products(
            (detritus=:D, nutrient=:N); fractions=(nutrient=:mortality_export_fraction,)
        ),
    ),
    linear_mortality_Z=Mortality(
        LinearMortality();
        plankton=:Z,
        bindings=(rate=:linear_mortality,),
        products=Products(
            (detritus=:D, nutrient=:N); fractions=(nutrient=:mortality_export_fraction,)
        ),
    ),
    quadratic_mortality_Z=Mortality(
        QuadraticMortality();
        plankton=:Z,
        bindings=(rate=:quadratic_mortality,),
        products=Products(
            (detritus=:D, nutrient=:N); fractions=(nutrient=:mortality_export_fraction,)
        ),
    ),
    remineralization_D=Remineralization(
        LinearRemineralization();
        sources=:D,
        destination=:N,
        bindings=(rate=:detritus_remineralization,),
    ),
)

"""Canonical named scientific processes for Onyx."""
process_definitions(::OnyxFamily) = ONYX_PROCESSES
