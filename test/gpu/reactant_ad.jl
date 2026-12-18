get!(ENV, "XLA_REACTANT_GPU_PREALLOCATE", "false")

import CUDA

CUDA.functional() || error("CUDA GPU is unavailable")

import Pkg, Reactant

packages = (
    "Agate",
    "Oceananigans",
    "OceanBioME",
    "CUDA",
    "Reactant",
    "Enzyme",
    "GPUCompiler",
    "LLVM",
)
versions = Dict(pkg.name => pkg.version for pkg in values(Pkg.dependencies()))
@info "Reactant GPU" julia = VERSION growth_precision = Float32 column_precision = Float64 packages = join(
    ("$name $(versions[name])" for name in packages), ", "
)
CUDA.versioninfo()

Reactant.set_default_backend("gpu")
@info "Reactant devices" devices = join(string.(Reactant.addressable_devices()), ", ")

include("../reactant/growth.jl")
include("../reactant/trajectory.jl")
include("../reactant/gradients.jl")
