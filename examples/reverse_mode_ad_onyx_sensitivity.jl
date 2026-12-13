# # [Reverse-mode AD in a SciML box model](@id reverse_mode_ad_onyx_sensitivity_example)

# A scalar objective can depend on many growth and grazing parameters. Here we
# differentiate the total phytoplankton biomass after 30 days of an Onyx box
# simulation. We then trace the gradient back to two biological traits that
# determine the predator–prey palatability matrix.

using Agate
using Agate: Onyx
using Agate.Construction: active_traits, realize_trait_parameters
using Agate.Library.Light: CyclicalPAR
using ADTypes: AutoEnzyme
using CairoMakie
import DifferentiationInterface
using Enzyme
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: remake, successful_retcode
using SciMLSensitivity
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Units: day

# ## Choose the parameters

# `active_parameters` selects the numerical inputs differentiated by the ODE
# adjoint. The palatability entries are derived from predator size preferences.

const TRAITS = active_traits(
    Onyx.OnyxFamily(),
    last(Onyx.construct_plus_recipe(; scalar_type=Float64));
    scalar_type=Float64,
    trait_selection=(specificity=(:Z_1,), optimum_predator_prey_ratio=(:Z_1,)),
)
const BGC = TRAITS.bgc
const ACTIVE = Agate.Runtime.active_parameters(
    BGC;
    maximum_growth_rate=(:P_1, :P_2),
    detritus_remineralization=true,
    palatability_matrix=((:Z_1, :P_1), (:Z_1, :P_2), (:Z_2, :P_1), (:Z_2, :P_2)),
    assimilation_matrix=((:Z_1, :P_1),),
)
const θ0 = copy(ACTIVE.values)
const τ0 = copy(TRAITS.values)
const TRACERS = Tuple(required_biogeochemical_tracers(BGC))
const PHYTOPLANKTON_INDICES = [findfirst(==(name), TRACERS) for name in (:P_1, :P_2)]
const INITIAL = (; N=7.0, D=0.01, P_1=0.01, P_2=0.1, Z_1=0.01, Z_2=0.01)
const TSPAN = (0.0, 30day)
const LIGHT = CyclicalPAR(-10)

function initial_conditions(::Type{T}) where {T}
    return T[getproperty(INITIAL, tracer) for tracer in TRACERS]
end

const PROBLEM = Agate.Runtime.ode_problem(
    BGC,
    initial_conditions(Float64),
    TSPAN;
    p=θ0,
    active_parameters=ACTIVE,
    auxiliary=(; PAR=t -> LIGHT(t)),
)

# ## Differentiate the final biomass

# One reverse-mode gradient gives the sensitivity to every selected parameter.
# We use SciMLSensitivity's Gauss adjoint and Enzyme's vector–Jacobian product.

const SENSEALG = SciMLSensitivity.GaussAdjoint(; autojacvec=SciMLSensitivity.EnzymeVJP())
const BACKEND = AutoEnzyme(; mode=Enzyme.set_runtime_activity(Enzyme.Reverse))

function total_phytoplankton(values)
    total = zero(eltype(values))
    for i in PHYTOPLANKTON_INDICES
        total += values[i]
    end
    return total
end

function final_biomass(theta; sensealg=nothing)
    problem = remake(PROBLEM; p=theta)
    options = (;
        abstol=1e-8,
        reltol=1e-8,
        saveat=TSPAN[end],
        save_start=false,
        save_end=true,
        save_everystep=false,
    )
    sol = if isnothing(sensealg)
        solve(problem, Tsit5(); options...)
    else
        solve(problem, Tsit5(); options..., sensealg)
    end
    return total_phytoplankton(Array(sol)[:, end])
end

parameter_gradient = DifferentiationInterface.gradient(
    theta -> final_biomass(theta; sensealg=SENSEALG), BACKEND, copy(θ0)
)

# Scaling by each reference parameter makes sensitivities easier to compare
# across parameters with different units and magnitudes.

scaled = abs.(θ0 .* parameter_gradient)
order = reverse(sortperm(scaled))
fig = Figure(; size=(850, 400))
ax = Axis(
    fig[1, 1]; xlabel="|θᵢ ∂J/∂θᵢ|", yticks=(1:length(order), collect(ACTIVE.labels)[order])
)
barplot!(ax, scaled[order]; direction=:x)
fig

# ## Differentiate the biological traits

# `active_traits` maps predator specificity and preferred predator-to-prey
# diameter ratio to the affected palatability entries. This mapping is
# differentiable, so we apply the chain rule to the parameter gradient above.

const TRAIT_INDICES = [
    only(findall(==(label), ACTIVE.labels)) for label in TRAITS.active_parameters.labels
]

function weighted_trait_map(tau, parameter_map, weights)
    parameters = parameter_map(tau)
    total = zero(eltype(tau))
    for i in eachindex(parameters, weights)
        total += parameters[i] * weights[i]
    end
    return total
end

trait_gradient = zeros(length(τ0))
Enzyme.autodiff(
    Enzyme.set_runtime_activity(Enzyme.Reverse),
    Enzyme.Const(weighted_trait_map),
    Enzyme.Active,
    Enzyme.Duplicated(copy(τ0), trait_gradient),
    Enzyme.Const(TRAITS.parameter_map),
    Enzyme.Const(parameter_gradient[TRAIT_INDICES]),
)

# A 10% change in the preferred predator-to-prey ratio alters the interaction
# strengths for both phytoplankton size classes.

function trait_parameters(tau)
    theta = copy(θ0)
    theta[TRAIT_INDICES] = realize_trait_parameters(TRAITS, tau)
    return theta
end

increased_ratio = copy(τ0)
increased_ratio[2] *= 1.1
updated_bgc = Agate.Runtime.parameterized(
    BGC, trait_parameters(increased_ratio); active_parameters=ACTIVE
)

palatability_fig = Figure(; size=(720, 310))
ax = Axis(
    palatability_fig[1, 1];
    xlabel="Prey phytoplankton",
    ylabel="Palatability to Z₁",
    xticks=(1:2, ["P₁", "P₂"]),
)
barplot!(
    ax,
    (1:2) .- 0.18,
    [BGC.parameters.palatability_matrix[1, j] for j in 1:2];
    width=0.34,
    label="Reference ratio",
)
barplot!(
    ax,
    (1:2) .+ 0.18,
    [updated_bgc.parameters.palatability_matrix[1, j] for j in 1:2];
    width=0.34,
    label="Ratio +10%",
)
axislegend(ax)
palatability_fig

# ## Check the trait sensitivities

# As an independent numerical check, reconstruct Onyx with slightly perturbed
# traits, run the ordinary box model and use central finite differences.

function ordinary_biomass(tau)
    ordinary = Onyx.construct(;
        scalar_type=Float64,
        parameters=(; specificity=(Z_1=tau[1],), optimum_predator_prey_ratio=(Z_1=tau[2],)),
    )
    problem = Agate.Runtime.ode_problem(
        ordinary, initial_conditions(Float64), TSPAN; auxiliary=(; PAR=t -> LIGHT(t))
    )
    sol = solve(
        problem,
        Tsit5();
        abstol=1e-10,
        reltol=1e-10,
        saveat=TSPAN[end],
        save_start=false,
        save_everystep=false,
    )
    @assert successful_retcode(sol)
    return total_phytoplankton(Array(sol)[:, end])
end

finite_difference = map(eachindex(τ0)) do i
    h = 1e-3 * τ0[i]
    plus, minus = copy(τ0), copy(τ0)
    plus[i] += h
    minus[i] -= h
    return (ordinary_biomass(plus) - ordinary_biomass(minus)) / (2h)
end
@assert all(isapprox.(trait_gradient, finite_difference; rtol=1e-2, atol=1e-6))

# The signed, scaled sensitivities show how the final biomass responds to a
# fractional change in each trait. The two differentiation methods agree.

fig = Figure(; size=(850, 320))
ax = Axis(fig[1, 1]; xlabel="τᵢ ∂J/∂τᵢ", yticks=(1:2, collect(TRAITS.labels)))
barplot!(
    ax, (1:2) .- 0.18, τ0 .* trait_gradient; direction=:x, width=0.34, label="Reverse AD"
)
barplot!(
    ax,
    (1:2) .+ 0.18,
    τ0 .* finite_difference;
    direction=:x,
    width=0.34,
    label="Finite difference",
)
axislegend(ax)
fig
