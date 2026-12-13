# # [Model with mixotrophy](@id mixotrophy)
#
# A mixotroph can grow using nutrients and light, while also eating other plankton.
# Here `M` grows using `N` and grazes on `P`. Both interactions are described by
# ordinary processes in one scientific model.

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
    Growth,
    Light,
    ModelDefinition,
    NutrientResponse,
    Smith,
    Monod,
    PreferentialGrazing,
    participants
using Oceananigans.Units: day

nothing #hide

# ## Components
#
# `N` is a nutrient pool, `P` is the prey, and `M` is the mixotroph. Each
# plankton component has one size class; its role comes from the processes.

components = (
    N=Pool(:nitrogen),
    P=Plankton(;
        states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[1.0]
    ),
    M=Plankton(;
        states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[4.0]
    ),
)
nothing #hide

# ## Processes
#
# `growth_M` takes nitrogen from `N`; its light and nutrient factors adjust
# the growth rate. `grazing_M` transfers material from living prey `P` to `M`,
# with the unassimilated part returned to `N`.

processes = (
    growth_M=Growth(;
        plankton=:M,
        reference_resource=:N,
        bindings=(maximum_rate=:maximum_growth_rate,),
        factors=(
            light=Light(Smith(); driver=:PAR),
            nutrients=NutrientResponse(
                Monod(); resource=:N, bindings=(half_saturation=:nutrient_half_saturation,)
            ),
        ),
    ),
    grazing_M=Consumption(
        PreferentialGrazing();
        consumers=:M,
        resources=:P,
        bindings=(
            maximum_rate=:maximum_predation_rate,
            half_saturation=:holling_half_saturation,
            palatability=:palatability_matrix,
            assimilation=:assimilation_matrix,
        ),
        unassimilated_products=:N,
    ),
)
nothing #hide

# ## Parameters
#
# Parameters supply the rates and preferences used above. The process `bindings`
# connect names such as `maximum_growth_rate` and `palatability_matrix` to the
# corresponding scientific quantities. The interaction matrices are derived
# from the size-related parameters when the model is constructed.

parameters = (
    maximum_growth_rate=Parameter(0.8 / day),
    alpha=Parameter(0.08 / day),
    nutrient_half_saturation=Parameter(0.2),
    maximum_predation_rate=Parameter(0.4 / day),
    holling_half_saturation=Parameter(0.15),
    optimum_predator_prey_ratio=ConstructionParameter(4.0; axes=:plankton),
    specificity=ConstructionParameter(0.5; axes=:plankton),
    protection=ConstructionParameter(0.0; axes=:plankton),
    assimilation_efficiency=ConstructionParameter(0.65; axes=:plankton),
    palatability_matrix=Parameter(
        DerivedDefault(
            AllometricPalatability();
            deps=(; optimum_predator_prey_ratio=1, specificity=1, protection=2),
        ),
    ),
    assimilation_matrix=Parameter(
        DerivedDefault(
            BroadcastConsumerAcrossResources(); deps=(; assimilation_efficiency=1)
        ),
    ),
)
nothing #hide

# ## Construct and inspect

# The definition combines the biological components, processes, and parameters.
definition = ModelDefinition(; components, processes, parameters)
bgc = construct(definition)

println("tracers: ", tracer_names(bgc))
println("drivers: ", auxiliary_field_names(bgc))
println("M grows as: ", participants(processes.growth_M).plankton)
println("M grazes as: ", participants(processes.grazing_M).consumer)

nothing #hide
