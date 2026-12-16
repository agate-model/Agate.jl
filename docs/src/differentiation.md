# Differentiable modelling

Automatic differentiation (AD) computes derivatives of biological rates, model
trajectories and ecological objectives. Here we illustrate its use for first-order
local sensitivity analysis. These derivatives also support gradient-based
optimisation (e.g. [Optimization.jl](https://docs.sciml.ai/Optimization/stable/)
[DixitRackauckas2023](@cite)), Bayesian inference using Hamiltonian Monte Carlo
(e.g. [Turing.jl](https://turinglang.org/) and
[AdvancedHMC.jl](https://turinglang.org/AdvancedHMC.jl/stable/)
[Ge2018, Xu2020](@cite)), and the training of machine-learning components within
coupled simulations (online hybrid modelling;
[SciMLSensitivity.jl](https://docs.sciml.ai/SciMLSensitivity/stable/) and
[Lux.jl](https://lux.csail.mit.edu/stable/)
[Rackauckas2020, Pal2023, Maddison2026](@cite)).

Derivative-based global sensitivity measures aggregate local derivatives across a
parameter distribution and complement variance-based methods such as Sobol indices
[SobolKucherenko2009](@cite), which can be computed using
[GlobalSensitivity.jl](https://docs.sciml.ai/GlobalSensitivity/stable/)
[DixitRackauckas2022](@cite).

## Automatic differentiation and finite differences

Consider the Monod nutrient limitation function, with nutrient concentration
``N`` and half-saturation concentration ``K``:

```math
f(K) = \frac{N}{N + K}.
```

How does nutrient limitation change as ``K`` increases? A central finite
difference approximates the local slope using two perturbed evaluations:

```math
f'(K) \approx \frac{f(K+h)-f(K-h)}{2h}.
```

AD instead applies the chain rule to the operations in the function, computing
the derivative to floating-point accuracy without selecting a perturbation
size. Finite differences provide a useful independent check, but large
perturbations introduce truncation error and small perturbations can amplify
round-off error [NocedalWright2006, GebremedhinWalther2020](@cite).

```@example monod_ad
using Agate.Library.Nutrients: monod_limitation
using ForwardDiff

f(K) = monod_limitation(0.5, K)
K = 0.5
h = 1e-4

automatic_differentiation = ForwardDiff.derivative(f, K)
finite_differences = (f(K + h) - f(K - h)) / (2h)
(; automatic_differentiation, finite_differences)
```

Both agree with the analytical derivative ``-N/(N+K)^2 = -0.5``.
The negative sign means that increasing the half-saturation concentration
reduces the fraction of nutrient-unlimited growth. The same
chain rule extends from individual biological rates to integrated model
trajectories.

The tangent represents the derivative computed by AD, while the secant connects
the two perturbed evaluations used by central finite differences. The perturbation
is enlarged to 0.25 in the figure to make the difference visible.

```@example monod_ad
using CairoMakie #hide
fig = Figure(; size=(700, 420)) #hide
ax = Axis(
    fig[1, 1]; xlabel="Half-saturation concentration, K", ylabel="Nutrient limitation"
) #hide
concentrations = range(0, 1.5; length=200) #hide
lines!(ax, concentrations, f.(concentrations); color=:black, label="Monod response") #hide
tangent_points = [K - 0.4, K + 0.4] #hide
lines!(
    ax,
    tangent_points,
    f(K) .+ automatic_differentiation .* (tangent_points .- K);
    color=:teal,
    linewidth=2,
    label="AD: tangent",
) #hide
scatter!(ax, [K], [f(K)]; color=:teal) #hide
secant_points = [K - 0.25, K + 0.25] #hide
lines!(
    ax,
    secant_points,
    f.(secant_points);
    color=:darkorange,
    linewidth=2,
    linestyle=:dash,
    label="Finite differences: secant",
) #hide
scatter!(ax, secant_points, f.(secant_points); color=:darkorange) #hide
axislegend(ax; position=:rt) #hide
fig #hide
```

## Choosing a differentiation mode

**Forward mode** propagates the sensitivity to an input through the model.
It is particularly useful for a small number of inputs and many outputs,
such as phytoplankton biomass at every depth and time in response to a
predator trait.

**Reverse mode** propagates sensitivities backwards from an output to the
inputs. It is particularly useful for many inputs and few outputs, such as
the gradient of cumulative particulate export with respect to biological
parameters. Reverse mode typically requires storing or recomputing
intermediate states [GebremedhinWalther2020](@cite).

## [Sensitivities and elasticities](@id parameter_elasticity)

If we increase a parameter ``θ`` by 1% and hold all other inputs fixed,
the change in a model output ``J`` is approximately
``0.01\,θ\,\partial J / \partial θ``. This estimate has the same units as ``J``.

**Elasticity** measures the fractional change in the output per fractional
change in the parameter. For positive ``J`` and ``θ``, the local elasticity is

```math
E_θ = \frac{θ}{J}\frac{\partial J}{\partial θ}
    = \frac{\partial \log J}{\partial \log θ}.
```

For example, if ``J`` is cumulative particulate export and ``E_θ = -2``,
a 1% increase in ``θ`` decreases export by approximately 2% near the reference
simulation.

Both AD modes can compute either measure. The forward-mode examples report
the change in net primary production in the box model and the change in
biomass in the column. Using the original units avoids dividing by zero
where either quantity vanishes. The reverse-mode example divides by
cumulative export to compare dimensionless elasticities across parameters
with different units.

Elasticity analysis is well established in ecological demography
([de Kroon et al., 1986](https://doi.org/10.2307/1938700) and
[de Kroon et al., 2000](https://doi.org/10.1890/0012-9658(2000)081%5B0607:EAROMA%5D2.0.CO;2)).
Normalised local sensitivities are also used for ocean particle export
([Dinauer et al., 2022](https://doi.org/10.1029/2021GB007131)).

## Examples

The two column examples share the light and mixing profiles described in the
[BATS-like 1D column](@ref bats_column_setup).

  - [Forward-mode AD in a SciML box model](@ref forward_mode_ad_box_model_example)
  - [Forward-mode AD in a 1D column](@ref forward_mode_ad_column_example)
  - [Reverse-mode AD in a 1D column](@ref reverse_mode_ad_column_example)
