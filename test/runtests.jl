using Agate
using ParallelTestRunner

# Each test file runs in its own module. Core fixtures are loaded per test;
# specialised diagnostic helpers are loaded only by tests that need them.
init_code = quote
    using Test
    include($(joinpath(@__DIR__, "test_helpers.jl")))
end

testsuite = Dict(
    splitext(file)[1] => :(include($(joinpath(@__DIR__, file)))) for
    file in readdir(@__DIR__) if
    startswith(file, "test_") && endswith(file, ".jl") && file != "test_helpers.jl"
)

function gpu_test(file, project)
    script = joinpath(@__DIR__, "gpu", file)
    # Julia 1.10 ignores [sources]. Its package test environment already has CUDA and Enzyme.
    VERSION < v"1.11" && return :(include($script))

    setup = "using Pkg; Pkg.instantiate(; allow_autoprecomp=false); include(only(ARGS))"
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$project -e $setup $script`
    # Replace the temporary Pkg.test load path with the selected project and stdlibs.
    load_path = Sys.iswindows() ? "@;@stdlib" : "@:@stdlib"
    return quote
        withenv("JULIA_LOAD_PATH" => $load_path) do
            @test success(pipeline($cmd; stdout, stderr))
        end
    end
end

# Run the GPU suites one at a time so they do not compete for device memory.
gpu_tests = Dict{String,Expr}()
if lowercase(get(ENV, "AGATE_TEST_CUDA", "0")) in ("1", "true", "yes")
    gpu = joinpath(@__DIR__, "gpu")
    gpu_tests["gpu_smoke"] = gpu_test("smoke.jl", gpu)
    gpu_tests["gpu_ad"] = gpu_test("ad.jl", gpu)
    if VERSION >= v"1.11"
        gpu_tests["gpu_reactant_ad"] = gpu_test("reactant_ad.jl", joinpath(gpu, "reactant"))
    else
        @info "Skipping Reactant GPU tests, which require Julia 1.11 or later."
    end
end

runtests(
    Agate,
    ARGS;
    testsuite=merge(testsuite, gpu_tests),
    init_code,
    serial=collect(keys(gpu_tests)),
    memory_per_worker=3 * 2^30,
)
