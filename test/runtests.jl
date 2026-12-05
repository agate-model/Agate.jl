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

# Keep the existing opt-in for running the GPU smoke test with the full suite.
if lowercase(get(ENV, "AGATE_TEST_CUDA", "0")) in ("1", "true", "yes")
    testsuite["gpu_smoke"] = :(include($(joinpath(@__DIR__, "gpu", "smoke.jl"))))
end

runtests(Agate, ARGS; testsuite, init_code, memory_per_worker=3 * 2^30)
