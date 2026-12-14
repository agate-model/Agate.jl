using Agate.Runtime: active_parameters, parameterized
using Oceananigans.Architectures: CPU, ReactantState

include("../spatial_growth.jl")

function growth_column(arch, rate; wrapped)
    grid = RectilinearGrid(
        arch, Float32; size=4, z=(-4.0f0, 0.0f0), topology=(Flat, Flat, Bounded)
    )
    bgc = Agate.Construction.construct(spatial_growth_definition(rate); grid)
    if arch isa ReactantState
        # Select inputs on the host and keep construction metadata out of the trace.
        active = active_parameters(bgc; maximum_growth_rate=(:P_1,))
        runtime = parameterized(bgc, copy(active.values); active_parameters=active)
        bgc = Reactant.to_rarray(Adapt.adapt(Array, runtime))
    end
    return HydrostaticFreeSurfaceModel(
        grid;
        biogeochemistry=wrapped ? OceanBioME.Biogeochemistry(bgc) : bgc,
        free_surface=Oceananigans.Models.ExplicitFreeSurface(),
    )
end
