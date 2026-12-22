# Run one case per fresh Julia process. The Darwin case needs an environment
# with both checkouts developed together so the intended Agate revision is used.
# julia --project=. benchmark/box_model.jl onyx
# julia --project=/path/to/environment benchmark/box_model.jl darwin
using Statistics: median

length(ARGS) == 1 && only(ARGS) in ("onyx", "darwin") ||
    error("Usage: julia --project=<env> benchmark/box_model.jl onyx|darwin")
const CASE = only(ARGS)

options = Base.JLOptions()
println("Case=$CASE Julia=$VERSION CPU=$(Sys.CPU_NAME) threads=$(Threads.nthreads())")
println("Project=", Base.active_project())
println(
    "Optimization=$(options.opt_level) compile=$(options.compile_enabled) " *
    "bounds=$(options.check_bounds) compiled_modules=$(options.use_compiled_modules) " *
    "pkgimages=$(options.use_pkgimages)",
)
@time "Import Agate" @eval using Agate
using Agate.Introspection: realized_rate_records, tracer_names
using Agate.Runtime: ode_problem
println("Agate ", pkgversion(Agate), " ", pathof(Agate))
if CASE == "darwin"
    @time "Import Darwin" @eval using Darwin
    println("Darwin ", pkgversion(Darwin), " ", pathof(Darwin))
end
flush(stdout)

function box_inputs(names)
    if CASE == "onyx"
        initial = (; N=7.0, D=1.0, P_1=0.01, P_2=0.01, Z_1=0.05, Z_2=0.05)
        return [initial[name] for name in names], (; PAR=100.0)
    end

    supply = (; DIC=2000.0, NO3=0.8, NO2=0.2, NH4=0.05, PO4=0.1, FeT=0.001, SiO2=10.0)
    all(in(names), keys(supply)) ||
        error("Missing a required Darwin nutrient or DIC tracer.")
    initial = map(names) do name
        return get(supply, name, endswith(string(name), "_chlorophyll") ? 0.005 : 0.1)
    end
    return initial, (; temperature=20.0, PAR=100.0)
end

function report_equations(bgc, names)
    records = realized_rate_records(bgc)
    terms = Dict(name => 0 for name in names)
    for record in records, route in record.routes
        terms[route.target] += 1
    end
    return println(
        "Tracers=$(length(names)) rates=$(length(records)) " *
        "routes=$(sum(values(terms))) max_terms=$(maximum(values(terms)))",
    )
end

function sample_rhs!(du, problem, evaluations)
    result = @timed for _ in 1:evaluations
        problem.f(du, problem.u0, problem.p, 0.0)
    end
    return (;
        ns=1e9 * result.time / evaluations,
        bytes=result.bytes / evaluations,
        allocations=Base.gc_alloc_count(result.gcstats) / evaluations,
    )
end

const MODEL = CASE == "onyx" ? Agate.Onyx : Darwin
@time "First construction" @eval bgc = MODEL.construct()
flush(stdout)
names = tracer_names(bgc)
initial, auxiliary = box_inputs(names)
@time "First ODE setup" @eval problem = ode_problem(bgc, initial, 10800.0; auxiliary)
flush(stdout)
du = fill(NaN, length(names))
@time "First RHS" @eval problem.f(du, problem.u0, problem.p, 0.0)
@assert all(isfinite, du) && any(!iszero, du)
println("Peak RSS through first RHS (bytes) = ", Sys.maxrss())
flush(stdout)

@time "Repeat construction" repeated = MODEL.construct()
@time "Repeat ODE setup" warmed = ode_problem(repeated, initial, 10800.0; auxiliary)
@assert tracer_names(repeated) == names
output = fill(NaN, length(names))
# Compile the sampling loop before timing batches.
sample_rhs!(output, warmed, 1)
@assert output == du
evaluations = CASE == "onyx" ? 1000 : 10
samples = [sample_rhs!(output, warmed, evaluations) for _ in 1:11]
@assert output == du
println(
    "Warm RHS median per call (11 samples of $evaluations) " *
    "ns=$(median(s.ns for s in samples)) bytes=$(median(s.bytes for s in samples)) " *
    "allocations=$(median(s.allocations for s in samples))",
)
flush(stdout)

# Keep introspection outside the timed calls and retain all tendencies for comparison.
report_equations(bgc, names)
println("Tendencies = ", collect(zip(names, du)))
