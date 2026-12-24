# Contributing to Agate.jl

Agate welcomes contributions to scientific formulations, model construction,
integrations, tests and documentation. Use
[GitHub issues](https://github.com/agate-model/Agate.jl/issues) to report bugs
or propose changes, and
[Discussions](https://github.com/agate-model/Agate.jl/discussions)
for questions about the package and its scientific interfaces.

## Reporting an issue

For bug reports, include a minimal runnable example, the full error message and
the Agate, Julia and relevant dependency versions. Include your operating system
and whether the problem occurs on CPU or GPU. Search the existing issues first
to see whether the problem has already been reported.

## Proposing changes

Fork or clone the [Agate repository](https://github.com/agate-model/Agate.jl),
create a feature branch and open a pull request against `main`. Describe the
scientific or technical change, any effect on existing APIs, and the tests and
documentation used to verify it. Small, focused changes are easiest to review.

## Development environment

Install [Julia](https://julialang.org/) (Julia 1.11 or newer), then from your
Agate checkout run:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

For scientific model examples, see [Defining models](docs/src/defining_models.md).
For the compiler and repository structure, see [Architecture](docs/src/architecture_overview.md).

## Tests

### CPU and automatic differentiation

Run the package test suite with:

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

Agate uses ParallelTestRunner.jl to execute test files separately. Worker
selection accounts for available CPU and memory, with a 3 GiB-per-worker budget
for memory-intensive Enzyme tests. You can select a worker count or a specific
test file:

```bash
julia --project=. -e 'using Pkg; Pkg.test(; test_args=`--jobs=1`)'
julia --project=. -e 'using Pkg; Pkg.test(; test_args=`--jobs=4`)'
julia --project=. -e 'using Pkg; Pkg.test(; test_args=`test_enzyme`)'
```

### GPU

GPU tests require a compatible NVIDIA GPU and CUDA driver. The Buildkite
smoke test exercises compiled Agate execution, sinking and OceanBioME NPD
coupling. Prepare its environment from the repository root:

```bash
JULIA_PKG_PRECOMPILE_AUTO=0 julia --project=test/gpu -e '
using Pkg
Pkg.instantiate()
Pkg.update(["OceanBioME", "Oceananigans"])
Pkg.status(["Agate", "OceanBioME", "Oceananigans"])
'
julia --project=test/gpu test/gpu/smoke.jl
```

To include the CUDA checks with the main test suite, run:

```bash
AGATE_TEST_CUDA=1 julia --project=. -e 'using Pkg; Pkg.test()'
```

The standard CPU/AD suite runs without CUDA.

## Formatting

Agate follows the [Julia Blue style](https://github.com/JuliaDiff/BlueStyle)
and formats Julia and Markdown using `.JuliaFormatter.toml`. Install the
JuliaFormatter version used in CI (2.14.12) in your default Julia environment:

```bash
julia -e 'using Pkg; Pkg.add(; name="JuliaFormatter", version=v"2.14.12")'
```

Format the repository from its root:

```bash
julia -e 'using JuliaFormatter; format("."; verbose=true)'
git diff --check
```

Review the diff for unintended changes before committing. CI checks whether
formatting leaves the repository unchanged.

### Julia type parameters

Use descriptive type-parameter names for persistent domain and runtime types
(for example, `CanonicalProcess{Process, SemanticFacts, BindingRefs}`). Use `T`
for a single generic type, `T1`, `T2`, etc. when types differ only by position,
and `N` for a count. Reserve `FT` for floating-point types and name value
parameters by their role, such as `Name`, `Index` or `Sign`.

## Process API

Put the formulation first when a process offers a choice of laws. Name participants,
products and other options with keywords. For example,
`Mortality(Linear(); plankton=:P, products=:D)` routes the loss from `P` to `D`.
Resolve shared selectors such as `Linear()` in the constructor. Keep the public
construction paths subject to the same validation.

Use `factors` for dimensionless multipliers. A ceiling on specific growth belongs
in `Growth(; rate_limit=...)` and applies after the factors. Keep resource withdrawals
and product routing explicit so that reading a concentration alone creates no flux.

Declare parameter names, axes and domains in `parameter_requirements`. Query the
configured process, factor or rate limit for its local requirements. Use `bindings`
to rename parameters and explicitly bind every use of a shared parameter.
Test the resulting tendencies and diagnostics, including limiting cases.

## Benchmarks

The grazing-scaling benchmark uses Agate's bundled Onyx reference model. Its
environment uses the local Agate checkout:

```bash
julia --project=benchmark benchmark/setup.jl
julia --project=benchmark benchmark/grazing_scaling.jl --quick
```

## Documentation

The documentation runs the examples in `examples/` with Literate.jl and builds
the site with Documenter.jl. The box tutorials use the bundled `Agate.Onyx`
model and a single phytoplankton population defined in `examples/npd_plankton.jl`.

Build from the repository root:

```bash
julia --project=docs docs/make.jl
```

Open `docs/build/index.html` to view the result. The standard build runs the
1D water-column example alongside the other tutorials.

`JULIA_DEBUG=Documenter` enables additional build diagnostics when needed.
Documentation changes should preserve runnable examples, scientific units and
working cross-references.

## Acknowledgements

This guide draws on the contribution guidelines of
[The Turing Way](https://github.com/the-turing-way/the-turing-way/blob/main/CONTRIBUTING.md)
and [OceanBioME](https://github.com/OceanBioME/OceanBioME.jl/blob/main/docs/src/contributing.md).
