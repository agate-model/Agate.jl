# Differentiable modelling

Agate exposes biological parameters as numerical inputs to compiled process equations. This supports differentiation of local rates, integrated model trajectories and ecological objectives without changing the scientific model definition.

## Choosing a differentiation mode

**Forward mode** propagates the effect of a small number of parameters through many outputs. For example, differentiating one predator–prey size preference can yield the sensitivity of phytoplankton biomass at every saved depth and time in a water-column simulation.

**Reverse mode** propagates a scalar objective back to many parameters. An objective such as cumulative particulate export at a specified depth can therefore yield gradients with respect to growth, grazing, nutrient affinity, mortality, remineralization and trait-derived interaction parameters.

The [forward-mode example](@ref forward_mode_ad_onyx_sensitivity_example) follows phytoplankton sensitivity to its growth rate in a SciML box model. The [1D column simulation](@ref 1D_column_example) and [reverse-mode column example](@ref reverse_mode_ad_column_example) share an [idealised seasonal column setup](@ref column_setup_example): a 200 m grid, prescribed irradiance and mixed-layer diffusivity, initial populations and sinking detritus. The reverse-mode example plots depth–time plankton distributions and particulate export, differentiates annual export at 100 m, and checks the remineralisation gradient against independently reconstructed finite differences.

## Scientific parameters and derived runtime values

Size-structured ecosystem models commonly derive plankton-specific rates from allometric relationships. In Onyx, a power law takes the form \(p(V)=aV^b\), where \(a\) is the prefactor and \(b\) the size-scaling exponent. The [reverse-mode column example](@ref reverse_mode_ad_column_example) holds the exponents fixed and reports elasticities of the prefactors governing maximum growth and maximum predation. This expresses the effect of changing an entire size-dependent relationship rather than changing each realised rate separately.

Predator feeding preferences are determined by the preferred predator-to-prey size ratio and specificity. Agate's `active_traits` maps these continuous construction traits to their derived runtime interactions. The example differentiates one predator's size-preference ratio through the Oceananigans trajectory and this trait map, reporting the scientific trait rather than individual palatability-matrix entries.

The example also reports the elasticity of the detritus remineralisation rate. A central finite difference of the full column trajectory independently checks the remineralisation derivative.

## Differentiation with OceanBioME and Oceananigans

Agate's compiled tendencies can be evaluated within OceanBioME's biogeochemistry wrapper and stepped by Oceananigans. CPU regression tests exercise reverse-mode Enzyme differentiation through actual Oceananigans time steps and compare signed gradients with central finite differences of the same wrapped model.

For GPU execution, Oceananigans supports `GPU()` grids. Agate's CUDA tests verify primal model execution, and a separate Enzyme test differentiates an Agate growth/light calculation **inside a CUDA kernel**. Oceananigans' `ReactantState()` workflow can compile differentiation through complete GPU-hosted time steps; the corresponding Agate/OceanBioME integration experiment runs separately from the device-kernel regression. These tests distinguish GPU-local rates from gradients of integrated host trajectories.

For numerical validation, compare signed AD gradients with central finite differences of the identical objective, initialized from the same state, on the same host and with the same solver settings. Repeating the finite difference at a second step size helps diagnose numerical cancellation and discretization error.
