# # [Model with bacterioplankton](@id detritus_bacteria)
#
# Bacteria can consume nonliving organic matter and also be eaten by other
# plankton. Here bacteria `B` consume particulate organic matter (`POM`), and
# zooplankton `Z` graze on the bacteria. A temperature factor modifies how
# quickly the bacteria consume POM.

using Agate.Components: Plankton, Pool
using Agate.Parameters:
    AllometricPalatability,
    BroadcastConsumerAcrossResources,
    ConstructionParameter,
    DerivedDefault,
    Parameter
using Agate.Construction: construct
using Agate.Introspection: auxiliary_field_names, tracer_names
using Agate.Processes:
    Consumption,
    ModelDefinition,
    Temperature,
    Q10,
    HeterotrophicConsumption,
    PreferentialGrazing,
    participants
using Oceananigans.Units: day

nothing #hide

# ## Components
#
# `POM` and `N` are material pools. `B` and `Z` are living plankton with
# one size class each; the processes specify who consumes whom.

components = (
    N=Pool(:nitrogen),
    POM=Pool(:nitrogen),
    B=Plankton(;
        states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[0.8]
    ),
    Z=Plankton(;
        states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[10.0]
    ),
)
nothing #hide

# ## Processes
#
# `consume_POM` transfers material from POM to bacteria, with a `Q10`
# temperature response. `graze_bacteria` transfers material from bacteria to
# zooplankton. Unassimilated material returns to `N` in both cases.

processes = (
    consume_POM=Consumption(
        HeterotrophicConsumption();
        consumers=:B,
        resources=:POM,
        bindings=(
            maximum_rate=:maximum_consumption_rate,
            half_saturation=:pom_half_saturation,
            substrate_preference=:substrate_preference,
            assimilation=:bacterial_assimilation,
        ),
        factors=(
            temperature=Temperature(
                Q10(:consumer);
                bindings=(
                    q10=:temperature_q10, reference_temperature=:reference_temperature
                ),
            ),
        ),
        unassimilated_products=:N,
    ),
    graze_bacteria=Consumption(
        PreferentialGrazing();
        consumers=:Z,
        resources=:B,
        bindings=(
            maximum_rate=:maximum_predation_rate,
            half_saturation=:holling_half_saturation,
            palatability=:living_palatability,
            assimilation=:living_assimilation,
        ),
        unassimilated_products=:N,
    ),
)
nothing #hide

# ## Parameters
#
# Process `bindings` connect biological rates and preferences to these named
# parameters. The grazing interaction matrices are derived from the size-related
# parameters when the model is constructed.

parameters = (
    maximum_consumption_rate=Parameter(0.8 / day),
    pom_half_saturation=Parameter(0.2),
    substrate_preference=Parameter(1.0),
    bacterial_assimilation=Parameter(0.65),
    temperature_q10=Parameter(2.0),
    reference_temperature=Parameter(20.0),
    maximum_predation_rate=Parameter(0.6 / day),
    holling_half_saturation=Parameter(0.1),
    optimum_predator_prey_ratio=ConstructionParameter(12.5; axes=:plankton),
    specificity=ConstructionParameter(0.4; axes=:plankton),
    protection=ConstructionParameter(0.0; axes=:plankton),
    assimilation_efficiency=ConstructionParameter(0.7; axes=:plankton),
    living_palatability=Parameter(
        DerivedDefault(
            AllometricPalatability();
            deps=(; optimum_predator_prey_ratio=1, specificity=1, protection=2),
        ),
    ),
    living_assimilation=Parameter(
        DerivedDefault(
            BroadcastConsumerAcrossResources(); deps=(; assimilation_efficiency=1)
        ),
    ),
)
nothing #hide

# ## Construct and inspect

definition = ModelDefinition(; components, processes, parameters)
bgc = construct(definition)

println("tracers: ", tracer_names(bgc))
println("drivers: ", auxiliary_field_names(bgc))
println("POM consumer: ", participants(processes.consume_POM).consumer)
println("living grazing prey: ", participants(processes.graze_bacteria).resource)

nothing #hide
