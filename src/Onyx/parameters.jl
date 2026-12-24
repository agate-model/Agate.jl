"""Parameter definitions and construction-time defaults for Onyx.

Interaction matrices use `DerivedDefault` providers whose dependencies are declared beside
their parameter definitions.
"""

import ..Parameters: parameter_definitions, Parameter, ConstructionParameter, DerivedDefault

using ..Library.Allometry: AllometricParam, PowerLaw
using Oceananigans.Units: day

using ..Parameters: AllometricPalatability, BroadcastConsumerAcrossResources

function parameter_definitions(::OnyxFamily)
    detritus_remin = 0.1213 / day
    law(prefactor, exponent) = AllometricParam(PowerLaw(); prefactor, exponent)

    return (
        detritus_remineralization=Parameter(detritus_remin),
        mortality_export_fraction=Parameter(0.2),
        linear_mortality=Parameter(8e-7),
        quadratic_mortality=Parameter(1e-6),
        maximum_growth_rate=Parameter(law(2 / day, -0.15)),
        nutrient_half_saturation=Parameter(law(0.17, 0.27)),
        alpha=Parameter(0.1953 / day),
        maximum_predation_rate=Parameter(law(30.84 / day, -0.16)),
        holling_half_saturation=Parameter(5.0),
        palatability_matrix=Parameter(
            DerivedDefault(
                AllometricPalatability();
                deps=(:optimum_predator_prey_ratio, :specificity, :protection),
            ),
        ),
        assimilation_matrix=Parameter(
            DerivedDefault(
                BroadcastConsumerAcrossResources(); deps=(:assimilation_efficiency,)
            ),
        ),
        optimum_predator_prey_ratio=ConstructionParameter(10.0; axes=:consumer),
        specificity=ConstructionParameter(0.3; axes=:consumer),
        protection=ConstructionParameter(0.0; axes=:resource),
        assimilation_efficiency=ConstructionParameter(0.32; axes=:consumer),
    )
end
