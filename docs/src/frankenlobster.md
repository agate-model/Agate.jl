# [FrankenLOBSTER.jl](@id FrankenLOBSTER)

[FrankenLOBSTER.jl](https://github.com/agate-model/FrankenLOBSTER.jl)
couples size-structured phytoplankton, zooplankton and bacteria to
OceanBioME's [LOBSTER](https://oceanbiome.github.io/OceanBioME.jl/stable/model_components/biogeochemical/LOBSTER/)
model. Phytoplankton take up nitrate and ammonium, bacteria consume
dissolved organic matter, and zooplankton graze on the living community.

## [How the coupling works](@id frankenlobster_coupling_reference)

Start with [a seasonal bloom in an OceanBioME box model](@ref npd_plankton_example)
to run the coupling with one phytoplankton population. FrankenLOBSTER uses
the same `NPDPlankton` interface with more biological interactions.

| Process                          | Exchange with OceanBioME                             |
|:-------------------------------- |:---------------------------------------------------- |
| Phytoplankton growth             | Uptake of `NO₃` and `NH₄`                            |
| Bacterial growth                 | Consumption of `DOM`                                 |
| Exudation, grazing and mortality | Release of dissolved, particulate or inorganic waste |

## Choose the components

`FrankenLOBSTER.construct_plankton` supplies the living community when you
want to choose your own detritus model. `FrankenLOBSTER.construct` supplies
both the living community and the model's configured detritus component.
