using Agate.Library.Allometry: AllometricParam, PowerLaw
using Agate.Parameters: DiameterIndexedVectorDefault

isdefined(@__MODULE__, :np_growth_definition) || include("plankton_models.jl")

growth_law(prefactor, exponent) = AllometricParam(PowerLaw(); prefactor, exponent)
growth_rate(rate) = rate
function growth_rate(prefactor, exponent)
    return DiameterIndexedVectorDefault(growth_law(prefactor, exponent); default=0)
end

function np_column_grid(arch, FT; nz=4)
    return RectilinearGrid(arch, FT; size=nz, z=(-nz, 0), topology=(Flat, Flat, Bounded))
end

function np_column(grid, bgc; wrapped, light_attenuation=nothing)
    biology = wrapped ? OceanBioME.Biogeochemistry(bgc; light_attenuation) : bgc
    return HydrostaticFreeSurfaceModel(
        grid;
        biogeochemistry=biology,
        free_surface=Oceananigans.Models.ExplicitFreeSurface(),
    )
end

function start_growth!(model)
    FT = eltype(model.grid)
    set!(model; N=one(FT), P_1=FT(0.1))
    return nothing
end

function set_growth_rates!(model, rates)
    biology = model.biogeochemistry
    runtime = if hasproperty(biology, :underlying_biogeochemistry)
        biology.underlying_biogeochemistry
    else
        biology
    end
    copyto!(runtime.parameters.p, rates)
    return nothing
end
