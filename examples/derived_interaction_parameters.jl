# # [Derived interaction parameters](@id derived_interaction_parameters_example)
#
# Predator-prey preferences often depend on organism size. This example defines
# a size-selective palatability relationship, uses it in a grazing process, and
# compares two food webs with different preferred predator:prey size ratios.
# The resulting matrices control the grazing rates in a short, well-mixed
# nitrogen-conserving box experiment.
#
# ## Size-selective palatability
#
# We use the illustrative relationship
#
# ```math
# a_{ij} = \exp\!\left[-\left(\frac{\log(d_i/d_j)-\log(R)}{w}\right)^2\right],
# ```
#
# where `d_i` and `d_j` are predator and prey diameters, `R` is the preferred
# predator:prey diameter ratio, and `w` controls the breadth of the preference.
# Palatability reaches one when the diameter ratio equals `R` and decreases
# for less preferred prey. We will compare `R = 4` with `R = 12`.
#
# ## Load dependencies

using Agate
using Agate.Components: Plankton, Pool
using Agate.Construction: active_traits, construct, realize_trait_parameters
using Agate.Introspection: interaction_matrix, tracer_indices
using Agate.Parameters: ConstructionParameter, DerivedDefault, Parameter
import Agate.Parameters: prepare_default
using Agate.Processes: Consumption, ModelDefinition, PreferentialGrazing
using Agate.Runtime: ode_problem
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode
using Oceananigans.Units: day
using CairoMakie
nothing #hide

# The [shared plotting helper](@ref plotting_helpers) compares the simulations.

include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: plot_tracer_timeseries
nothing #hide

# ## Define a derived parameter
#
# `SizeSelectivePalatability` identifies the scientific relationship. The
# `prepare_default` method receives the *realized* consumer and resource labels
# for the matrix bound to the grazing process. It uses those labels to calculate
# all predator:prey diameter ratios once. The returned numerical function then
# evaluates the relationship for different `R` and `w` values, without repeating
# this structural lookup.

struct SizeSelectivePalatability end

function prepare_default(::SizeSelectivePalatability, _owner, layout, parameter)
    consumers, prey = parameter.storage_labels
    diameter(label) =
        layout.size_class_diameters[something(findfirst(==(label), layout.size_classes))]
    diameter_ratios = [diameter(c) / diameter(p) for c in consumers, p in prey]

    return params -> exp.(
        -(
            (log.(diameter_ratios ./ params.preferred_ratio) ./ params.preference_width) .^ 2
        ),
    )
end
nothing #hide

# The kernel receives only the parameters listed in `deps`. Both values are
# construction parameters: they determine the interaction matrix, but do not
# appear as separate entries in the compiled model's runtime parameters.
# The matrix dimensions come from the `palatability` process slot.
#
# ## Define a small grazing food web
#
# Three phytoplankton size classes (`P_1` to `P_3`) are prey for two zooplankton
# size classes (`Z_1` and `Z_2`). Grazing transfers the assimilated fraction of
# consumed nitrogen into predators and the remainder into the dissolved pool `N`.
# No external nutrient source is needed for this short closed experiment.

components = (;
    N=Pool(:nitrogen),
    P=Plankton(;
        states=(; nitrogen=:nitrogen),
        reference_state=:nitrogen,
        size_structure=[2.0, 6.0, 12.0],
    ),
    Z=Plankton(;
        states=(; nitrogen=:nitrogen),
        reference_state=:nitrogen,
        size_structure=[24.0, 60.0],
    ),
)

processes = (;
    grazing=Consumption(
        PreferentialGrazing();
        consumers=:Z,
        resources=:P,
        unassimilated_products=:N,
        bindings=(;
            maximum_rate=:maximum_grazing_rate,
            half_saturation=:grazing_half_saturation,
            palatability=:palatability_matrix,
            assimilation=:assimilation_matrix,
        ),
    ),
)

parameters = (;
    maximum_grazing_rate=Parameter(0.8 / day),
    grazing_half_saturation=Parameter(0.2),
    assimilation_matrix=Parameter(0.7),
    preferred_ratio=ConstructionParameter(4.0),
    preference_width=ConstructionParameter(0.6),
    palatability_matrix=Parameter(
        DerivedDefault(
            SizeSelectivePalatability(); deps=(:preferred_ratio, :preference_width)
        ),
    ),
)

definition = ModelDefinition(; components, processes, parameters)
nothing #hide

# ## Compare the realized interaction matrices
#
# Each model has the same component sizes and grazing equation. We change only
# the preferred predator:prey size ratio. At `R = 4`, `Z_1` most strongly
# prefers `P_2` (24/6 = 4). At `R = 12`, it prefers `P_1` (24/2 = 12).

ratio4 = construct(definition)
ratio12 = construct(definition; parameter_overrides=(; preferred_ratio=12.0))

matrix4 = interaction_matrix(ratio4, :palatability_matrix)
matrix12 = interaction_matrix(ratio12, :palatability_matrix)
@assert matrix4.matrix[1, 2] > matrix4.matrix[1, 1] #hide
@assert matrix12.matrix[1, 1] > matrix12.matrix[1, 2] #hide
nothing #hide

# The row and column labels come from Agate's realized consumer/resource axes.
# A single color scale makes the changes in selectivity directly comparable.

function plot_palatability!(fig, column, table; title)
    ax = Axis(
        fig[1, column];
        title,
        xlabel="Prey",
        ylabel="Predator",
        xticks=(1:length(table.columns), string.(table.columns)),
        yticks=(1:length(table.rows), string.(table.rows)),
        yreversed=true,
        aspect=DataAspect(),
    )
    return heatmap!(
        ax, 1:length(table.columns), 1:length(table.rows), table.matrix'; colorrange=(0, 1)
    )
end

matrix_fig = Figure(; size=(900, 350), fontsize=15)
hm = plot_palatability!(matrix_fig, 1, matrix4; title="Preferred ratio = 4")
plot_palatability!(matrix_fig, 2, matrix12; title="Preferred ratio = 12")
Colorbar(matrix_fig[1, 3], hm; label="Palatability")
save("derived_interaction_parameters_matrices.png", matrix_fig)
matrix_fig

# ## Update the numerical relationship without changing the structure
#
# For repeated parameter evaluation, `active_traits` prepares the same
# numerical derivation once for the fixed food-web structure. Its
# `realize_trait_parameters` function updates the six palatability entries
# associated with the selected construction trait. This is also the path used
# when computing sensitivities to construction traits.

traits = active_traits(definition; trait_selection=(; preferred_ratio=true))
p4 = realize_trait_parameters(traits, [4.0])
p12 = realize_trait_parameters(traits, [12.0])
@assert length(p4) == 6 && p4 != p12 #hide
nothing #hide

# ## Run the food webs as well-mixed box models
#
# Both simulations start with identical nitrogen inventories. Because grazing
# transfers nitrogen between prey, predators, and `N`, the sum of these
# inventories remains constant. The difference is which prey contribute most
# strongly to predator growth.

initial_conditions = (; N=0.0, P_1=0.35, P_2=0.30, P_3=0.25, Z_1=0.08, Z_2=0.06)

function simulate_grazing(bgc)
    problem = ode_problem(bgc, initial_conditions, 8day)
    solution = solve(problem, Tsit5(); saveat=0.25day)
    @assert successful_retcode(solution)
    @assert isapprox(sum(solution.u[1]), sum(solution.u[end]); atol=1e-8)
    return solution
end

solution4 = simulate_grazing(ratio4)
solution12 = simulate_grazing(ratio12)
idx = tracer_indices(ratio4)
@assert solution4.u[end][idx.P_1] > solution12.u[end][idx.P_1] #hide
nothing #hide

# ## Compare prey and predator trajectories
#
# The same two grazing parameters generate different prey trajectories because
# the derived palatability matrices allocate ingestion differently. We also
# plot the combined biomass of the two predators.

function selected_timeseries(solution, idx)
    return (;
        P_1=solution[idx.P_1, :],
        P_2=solution[idx.P_2, :],
        P_3=solution[idx.P_3, :],
        Z_total=solution[idx.Z_1, :] .+ solution[idx.Z_2, :],
    )
end

runs = [
    "Preferred ratio = 4" => selected_timeseries(solution4, idx),
    "Preferred ratio = 12" => selected_timeseries(solution12, idx),
]

simulation_fig = plot_tracer_timeseries(
    solution4.t ./ day,
    runs;
    tracers=(:P_1, :P_2, :P_3, :Z_total),
    titles=("Small prey", "Medium prey", "Large prey", "Total zooplankton"),
    columns=2,
    size=(900, 620),
    legend_position=:rt,
)
save("derived_interaction_parameters_simulation.png", simulation_fig)
simulation_fig

# `prepare_default` lets a model family use its own scientific relationship
# while sharing Agate's usual parameter realization, grazing compilation, and
# sensitivity interfaces. See the [API reference](../api.md) for the method
# contract and the [Scientific model concepts](@ref scientific_model_concepts_guide)
# guide for how derived parameters fit into model definitions.
