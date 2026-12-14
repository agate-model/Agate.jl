# # [Implementing a custom light response](@id custom_photoinhibition_example)
#
# Photoinhibition reduces phytoplankton growth when irradiance exceeds its
# optimum. This example defines a custom light response, uses it in Agate's
# `Growth` process, and compares simulated phytoplankton concentrations under
# three constant irradiance treatments.
#
# ## Light limitation and photoinhibition
#
# A common saturating light response keeps increasing with irradiance. To
# represent photoinhibition, use an illustrative dimensionless response
#
# ```math
# f_I(I) = \frac{I}{I_{\mathrm{opt}}}
#          \exp\!\left(1 - \frac{I}{I_{\mathrm{opt}}}\right).
# ```
#
# Here `I` is photosynthetically active radiation (PAR), and `I_opt` is its
# optimum. The response is zero in darkness, reaches one at the optimum and
# declines above it. The values below are illustrative, rather than a fit to
# a particular species.
#
# ## Loading dependencies
#
# Agate supplies the model components, scientific processes, and interfaces for
# defining new response factors. `OrdinaryDiffEq` will integrate the resulting
# model, while CairoMakie and the shared plotting helpers display its output.

using Agate
using Agate.Components: Plankton, Pool
using Agate.Construction: construct
using Agate.Introspection: tracer_indices
using Agate.Parameters: Parameter
using Agate.Processes:
    AbstractFormulation,
    Growth,
    Light,
    ModelDefinition,
    Monod,
    NutrientResponse,
    ParameterRequirement
using Agate.Runtime: ode_problem
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode
using Oceananigans.Units: day
using CairoMakie
nothing #hide

# We use the [shared plotting helpers](@ref plotting_helpers) to compare the
# simulated nutrient and phytoplankton time series below.

include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: plot_tracer_timeseries
nothing #hide

# ## Define the formulation
#
# `Photoinhibition` identifies the scientific equation. A formulation declares
# its parameter requirements, and the `Light` wrapper supplies the environmental
# irradiance and the model-specific parameter bindings. The optimal irradiance
# is strictly positive for every realized plankton class.

struct Photoinhibition <: AbstractFormulation end

function Agate.Processes.parameter_requirements(::Photoinhibition)
    return (ParameterRequirement(:optimal_irradiance, (:plankton,); domain=:positive),)
end
nothing #hide

# `factor_value` implements the photoinhibition equation above. Agate supplies
# the prescribed irradiance and the resolved optimum for each plankton class.
# The dimensionless result scales the specific growth rate, reaching one at
# optimal PAR.

Agate.Processes.factor_value(::Photoinhibition, I, I_opt) = (I / I_opt) * exp(1 - I / I_opt)
nothing #hide

# Use `Light` to read the prescribed PAR driver. Its binding associates
# the `optimal_irradiance` requirement with the model parameter of the same name.
# The numerical optimum is supplied when the model is constructed.

light_factor = Light(
    Photoinhibition(); driver=:PAR, bindings=(; optimal_irradiance=:optimal_irradiance)
)
nothing #hide

# ## Construct the model
#
# Phytoplankton `P_1` grows by taking up nitrogen from `N`. A built-in Monod
# nutrient factor represents the effect of nitrogen availability, while the
# new light factor accounts for photoinhibition. `Growth` handles the transfer
# of nitrogen from the nutrient pool into phytoplankton biomass.

components = (;
    N=Pool(:nitrogen),
    P=Plankton(;
        states=(; nitrogen=:nitrogen), reference_state=:nitrogen, size_structure=[1.0]
    ),
)

processes = (;
    growth=Growth(;
        plankton=:P,
        reference_resource=:N,
        bindings=(; maximum_rate=:maximum_growth_rate),
        factors=(;
            light=light_factor,
            nutrients=NutrientResponse(
                Monod(); resource=:N, bindings=(; half_saturation=:nutrient_half_saturation)
            ),
        ),
    ),
)

parameter_definitions = (;
    maximum_growth_rate=Parameter(0.8 / day),
    optimal_irradiance=Parameter(100.0),
    nutrient_half_saturation=Parameter(0.2),
)

light_bgc = construct(ModelDefinition(; components, processes, parameter_definitions))
initial_conditions = (; N=5.0, P_1=0.1)
tracer_index = tracer_indices(light_bgc)
nothing #hide

# ## Run three light treatments
#
# All simulations begin with the same nitrogen and phytoplankton concentrations.
# Only prescribed PAR differs. `ode_problem` makes an ordinary differential
# equation problem from the Agate model; `Tsit5()` integrates it for four days.

function simulate_box(bgc, PAR)
    problem = ode_problem(bgc, initial_conditions, 4day; auxiliary=(; PAR))
    solution = solve(problem, Tsit5(); saveat=0.25day)
    @assert successful_retcode(solution)
    return solution
end

light_levels = (25.0, 100.0, 300.0)
light_solutions = map(PAR -> simulate_box(light_bgc, PAR), light_levels)
nothing #hide

# ## Compare the simulated time series
#
# PAR = 100 is the optimum; PAR = 300 is on the inhibited side of the
# response, while PAR = 25 is light-limited. The shared plotting helper
# compares the phytoplankton and nutrient time series across treatments.

runs = [
    "PAR = $(Int(PAR))" =>
        (; P_1=solution[tracer_index.P_1, :], N=solution[tracer_index.N, :]) for
    (PAR, solution) in zip(light_levels, light_solutions)
]

fig = plot_tracer_timeseries(
    first(light_solutions).t ./ day,
    runs;
    tracers=(:P_1, :N),
    titles=("Phytoplankton", "Dissolved nitrogen"),
    columns=2,
    size=(900, 400),
    legend_position=:lt,
)
save("custom_photoinhibition.png", fig)
fig

# Custom scientific responses can be contributed to Agate.jl for reuse across
# models. See the [contributor guide](../contributing.md) to get involved.
