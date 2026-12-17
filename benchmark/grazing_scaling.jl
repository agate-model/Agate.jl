using Agate
using Agate: Onyx
using BenchmarkTools
using OceanBioME: Biogeochemistry, PrescribedPhotosyntheticallyActiveRadiation
using Oceananigans
using Oceananigans.Architectures: CPU, GPU
using Oceananigans.Fields: FunctionField
using Oceananigans.Grids: Periodic, Bounded

const USE_GPU = "--gpu" in ARGS
const QUICK = "--quick" in ARGS
const EXTENDED = "--extended" in ARGS
QUICK && EXTENDED && error("Use at most one of --quick and --extended")
const PFT_COUNTS = QUICK ? (2, 4) : (EXTENDED ? (2, 4, 8, 16) : (2, 4, 8))
const FLOAT = Float32

if USE_GPU
    import CUDA
    CUDA.functional() || error("CUDA is not functional on this machine")
end

const ARCH = USE_GPU ? GPU() : CPU()

@inline benchmark_PAR(x, y, z, t) = FLOAT(100)

function matched_size_structure(n)
    phytoplankton = exp.(range(log(FLOAT(1)), log(FLOAT(20)); length=n))
    zooplankton = FLOAT(10) .* phytoplankton
    return (; phytoplankton=(P=phytoplankton,), zooplankton=(Z=zooplankton,))
end

function benchmark_grid()
    # Large enough that GPU measurements are not purely launch latency, while still
    # keeping the benchmark light enough for routine developer/CI use.
    size = USE_GPU ? (32, 32, 16) : (8, 8, 8)
    return RectilinearGrid(
        ARCH,
        FLOAT;
        topology=(Periodic, Periodic, Bounded),
        size,
        x=(FLOAT(0), FLOAT(size[1])),
        y=(FLOAT(0), FLOAT(size[2])),
        z=(FLOAT(-size[3]), FLOAT(0)),
    )
end

function build_model(n)
    grid = benchmark_grid()
    clock = Clock(; time=zero(grid))
    PAR = FunctionField{Center,Center,Center}(benchmark_PAR, grid; clock)
    light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(PAR)
    bgc = Onyx.construct(; grid, size_structure=matched_size_structure(n))
    biogeochemistry = Biogeochemistry(bgc; light_attenuation)

    # Disable resolved advection so the scaling signal is dominated by tracer/BGC work.
    model = NonhydrostaticModel(grid; clock, biogeochemistry, advection=nothing)

    plankton = merge(
        NamedTuple{Tuple(Symbol(:P_, i) for i in 1:n)}(ntuple(_ -> FLOAT(0.02), n)),
        NamedTuple{Tuple(Symbol(:Z_, i) for i in 1:n)}(ntuple(_ -> FLOAT(0.05), n)),
    )
    set!(model; N=FLOAT(7), D=FLOAT(0.01), plankton...)
    return model
end

sync_backend() = USE_GPU ? CUDA.synchronize() : nothing

function timed_step!(model)
    time_step!(model, FLOAT(60))
    sync_backend()
    return nothing
end

function started_model(n)
    model = build_model(n)
    timed_step!(model)
    return model
end

function benchmark_case(n)
    start_ns = time_ns()
    started_model(n)
    build_warm_seconds = (time_ns() - start_ns) * 1e-9

    # Measure the same second step for each sample, excluding setup and the first step.
    trial = @benchmark timed_step!(model) setup = (model = started_model($n)) samples = (
        QUICK ? 5 : 10
    ) evals = 1
    median_seconds = BenchmarkTools.median(trial).time * 1e-9
    return build_warm_seconds, median_seconds
end

function main()
    backend_name = USE_GPU ? "GPU" : "CPU"
    println("Agate-Onyx grazing/PFT scaling benchmark ($backend_name)")
    println(
        "grid = ",
        size(benchmark_grid()),
        ", Float32, complete time_step!, advection=nothing",
    )
    println("P/Z\tedges\tbuild+warm_s\tmedian_ms\trelative_to_2P2Z")

    base = nothing
    for n in PFT_COUNTS
        build_warm_seconds, seconds = benchmark_case(n)
        isnothing(base) && (base = seconds)
        println(
            n,
            "/",
            n,
            '\t',
            n * n,
            '\t',
            round(build_warm_seconds; digits=3),
            '\t',
            round(1e3 * seconds; digits=4),
            '\t',
            round(seconds / base; digits=3),
        )
    end

    return nothing
end

main()
