# # [Implementing a custom temperature response](@id custom_temperature_response_example)
#
# Temperature can limit phytoplankton growth at both cold and warm extremes.
# This example implements a peaked thermal response, uses it in a growth
# process and compares phytoplankton concentrations across four temperature
# treatments in a well-mixed box model.
#
# ## A peaked thermal response
#
# The following illustrative response is zero outside a temperature interval
# and reaches one at its midpoint:
#
# ```math
# f_T(T) = \begin{cases}
# \displaystyle \frac{4(T-T_{\min})(T_{\max}-T)}{(T_{\max}-T_{\min})^2},
# & T_{\min}<T<T_{\max}, \\
# 0, & \text{otherwise}.
# \end{cases}
# ```
#
# Here `T` is the prescribed water temperature in degrees Celsius, while
# `T_min` and `T_max` are the lower and upper physiological limits.
# For limits of 10 and 30 degrees Celsius, the response peaks at 20 degrees
# Celsius. This curve is intended to illustrate the extension interface rather
# than represent a particular species.
#
# ## Load dependencies
#
# Agate defines the model and response interface. OrdinaryDiffEq integrates
# the box model, and the shared plotting helper compares its time series.

using Agate
using Agate.Components: Plankton, Pool
using Agate.Construction: construct
using Agate.Diagnostics: biogeochemical_diagnostics
using Agate.Introspection: tracer_indices
using Agate.Parameters: Parameter
using Agate.Processes:
    AbstractFactor,
    AbstractFormulation,
    FactorDriver,
    Growth,
    ModelDefinition,
    Monod,
    NutrientResponse,
    ParameterSlot
using Agate.Runtime: ode_problem
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode
using Oceananigans.Units: day
using CairoMakie
nothing #hide

include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
using .AgateExamplePlots: plot_tracer_timeseries
nothing #hide

# ## Define the formulation
#
# `PeakedTemperature` identifies the equation. A separate factor type holds
# its parameter bindings, allowing Agate to use the response in `Growth`.

struct PeakedTemperature <: AbstractFormulation end

struct PeakedTemperatureFactor <: AbstractFactor
    formulation::PeakedTemperature
    bindings::NamedTuple
end
nothing #hide

# The factor reads the prescribed `temperature` driver. Its two parameter
# slots are realized for each plankton class. The ordered-slot declaration
# enforces `minimum_temperature < maximum_temperature` during model
# construction and subsequent parameter updates, keeping the thermal interval
# physically meaningful.

Agate.Processes.authored_parameter_bindings(f::PeakedTemperatureFactor) = f.bindings
Agate.Processes.factor_inputs(::PeakedTemperatureFactor) = (FactorDriver(:temperature),)
function Agate.Processes.parameter_slots(::PeakedTemperature)
    return (
        ParameterSlot(:minimum_temperature, (:plankton,)),
        ParameterSlot(:maximum_temperature, (:plankton,)),
    )
end
function Agate.Processes.parameter_ordered_slots(::PeakedTemperature)
    return (:minimum_temperature => :maximum_temperature,)
end
nothing #hide

# `factor_value` evaluates the dimensionless thermal multiplier. It returns
# zero outside the physiological interval and follows the peaked curve inside.

function Agate.Processes.factor_value(::PeakedTemperature, T, minimum, maximum)
    minimum < T < maximum || return zero(T)
    return 4 * (T - minimum) * (maximum - T) / (maximum - minimum)^2
end
nothing #hide

# ## Construct a nutrient-phytoplankton model
#
# One plankton size class (`P_1`) takes up nitrogen from `N`. Growth is
# limited by a built-in Monod nutrient response and the new temperature
# factor. The thermal parameters are supplied through named bindings.

components = (;
    N=Pool(:nitrogen),
    P=Plankton(;
        states=(; nitrogen=:nitrogen), reference_state=:nitrogen, size_structure=[1.0]
    ),
)

temperature_factor = PeakedTemperatureFactor(
    PeakedTemperature(),
    (; minimum_temperature=:minimum_temperature, maximum_temperature=:maximum_temperature),
)

processes = (;
    growth=Growth(;
        plankton=:P,
        reference_resource=:N,
        bindings=(; maximum_rate=:maximum_growth_rate),
        factors=(;
            temperature=temperature_factor,
            nutrients=NutrientResponse(
                Monod(); resource=:N, bindings=(; half_saturation=:nutrient_half_saturation)
            ),
        ),
    ),
)

parameters = (;
    maximum_growth_rate=Parameter(0.8 / day),
    minimum_temperature=Parameter(10.0),
    maximum_temperature=Parameter(30.0),
    nutrient_half_saturation=Parameter(0.2),
)

bgc = construct(ModelDefinition(; components, processes, parameters))
initial_conditions = (; N=5.0, P_1=0.1)
tracer_index = tracer_indices(bgc)
nothing #hide

# ## Simulate different temperatures
#
# Each simulation starts with the same nitrogen and plankton concentrations.
# Only the prescribed temperature changes. The 8-degree treatment is below
# the lower limit, 20 degrees is optimal, and 15 and 28 degrees give
# intermediate growth responses.

function simulate_temperature(bgc, T)
    problem = ode_problem(bgc, initial_conditions, 4day; auxiliary=(; temperature=T))
    solution = solve(problem, Tsit5(); saveat=0.25day)
    @assert successful_retcode(solution)
    return solution
end

temperatures = (8.0, 15.0, 20.0, 28.0)
solutions = map(T -> simulate_temperature(bgc, T), temperatures)
nothing #hide

# ## Compare the simulated time series
#
# The temperature response changes the phytoplankton growth rate while the
# `Growth` process transfers nitrogen from the nutrient pool into biomass.
# The two panels show the resulting phytoplankton and dissolved nitrogen
# concentrations across all four temperature treatments.

runs = [
    "T = $(Int(T)) degrees C" =>
        (; P_1=solution[tracer_index.P_1, :], N=solution[tracer_index.N, :]) for
    (T, solution) in zip(temperatures, solutions)
]

fig = plot_tracer_timeseries(
    first(solutions).t ./ day,
    runs;
    tracers=(:P_1, :N),
    titles=("Phytoplankton", "Dissolved nitrogen"),
    columns=2,
    size=(900, 400),
    legend_position=:lt,
)
save("custom_temperature_response.png", fig)
fig

final_biomass = map(s -> s.u[end][tracer_index.P_1], solutions)
@assert final_biomass[3] > final_biomass[2] > final_biomass[4] > final_biomass[1]
nothing #hide

# ## Inspect the compiled temperature response
#
# Diagnostics can evaluate the same temperature factor used in the simulated
# growth rate. At 28 degrees Celsius, the illustrative curve has a value of
# 0.36, compared with 1 at the 20-degree optimum.

temperature_diagnostic = biogeochemical_diagnostics(
    bgc, PeakedTemperatureFactor; tracer=:P_1
)
response_at_28 = only(
    temperature_diagnostic(bgc, initial_conditions; auxiliary=(; temperature=28.0))
)
@assert isapprox(response_at_28, 0.36)
response_at_28

# The [biogeochemical diagnostics guide](@ref biogeochemical_diagnostics_guide)
# describes the other process and factor selectors.

# Custom scientific responses can be contributed to Agate.jl for reuse across
# models. See the [contributor guide](../contributing.md) to get involved.
