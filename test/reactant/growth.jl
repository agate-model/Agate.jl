# Reactant uses CUDA.jl to compile KernelAbstractions kernels even on CPU.
import CUDA
using Adapt, Agate, OceanBioME, Oceananigans, Reactant, Test
using Oceananigans.Fields: interior
using Agate.Runtime: active_parameters, parameterized
using Oceananigans.Architectures: CPU, ReactantState, architecture
using Oceananigans.TimeSteppers: first_time_step!, reset!

include("../np_growth.jl")

function growth_column(arch, rate; wrapped, FT=Float32, active_rate=arch isa ReactantState)
    grid = RectilinearGrid(arch, FT; size=4, z=(-4, 0), topology=(Flat, Flat, Bounded))
    bgc = growth_bgc(grid, np_growth_definition(rate); active_rate)
    return HydrostaticFreeSurfaceModel(
        grid;
        biogeochemistry=wrapped ? OceanBioME.Biogeochemistry(bgc) : bgc,
        free_surface=Oceananigans.Models.ExplicitFreeSurface(),
    )
end

function growth_bgc(grid, definition; active_rate, sinking_tracers=nothing)
    bgc = Agate.Construction.construct(definition; grid, sinking_tracers)
    if active_rate
        # Select inputs on the host and keep construction metadata out of the trace.
        active = active_parameters(bgc; maximum_growth_rate=(:P_1,))
        bgc = parameterized(bgc, copy(active.values); active_parameters=active)
    end
    if architecture(grid) isa ReactantState
        return Reactant.to_rarray(Adapt.adapt(Array, bgc))
    end
    return bgc
end

function start_growth!(model)
    FT = eltype(model.grid)
    set!(model; N=one(FT), P_1=FT(0.1))
    return nothing
end

function step_growth!(model, step)
    dt = eltype(model.grid)(300)
    if step == 1
        first_time_step!(model, dt)
    else
        time_step!(model, dt)
    end
    return nothing
end
