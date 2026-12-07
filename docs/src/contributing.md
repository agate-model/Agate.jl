# Contributors Guide

**Welcome to the Agate repository!**
We're excited you're here and want to contribute.

We hope that these guidelines make it as easy as possible to get involved.
If you have any questions that aren't discussed below, please let us know by:

  - [Opening a GitHub issue](https://github.com/agate-model/Agate.jl/issues/new)

  - [Creating a GitHub discussion](https://github.com/agate-model/Agate.jl/discussions/new/choose)

We welcome all contributions from documentation to testing to writing code.
Don't let trying to be perfect get in the way of being good - exciting ideas are more important than perfect pull requests.

## Where to start: issues

The simplest way to contribute to Agate is to create or comment on issues and discussions. Before you open a new issue, please check if any of our [open issues](https://github.com/agate-model/Agate.jl/issues) covers your idea already.

Particularly useful issues for us are bug reports:

  - Provide an explicit code snippet --- not just a link --- that reproduces the bug in the latest tagged version of Agate. This is sometimes called the ["minimal working example"](https://en.wikipedia.org/wiki/Minimal_working_example). Reducing bug-producing code to a minimal example can dramatically decrease the time it takes to resolve an issue.

  - Paste the _entire_ error received when running the code snippet, even if it's unbelievably long.

  - Use triple backticks (e.g., `some_code; and_some_more_code;`) to enclose code snippets, and other [markdown formatting syntax](https://docs.github.com/en/github/writing-on-github/getting-started-with-writing-and-formatting-on-github/basic-writing-and-formatting-syntax) to make your issue easy and quick to read.

  - Report the Agate version, Julia version, machine and any other possibly useful details of the computational environment in which the bug was created.

Discussions are recommended for asking questions about (for example) the user interface, implementation details, science, and life in general.

## Making a change with a pull request

We appreciate all contributions to Agate.
**THANK YOU** for helping us.

We follow the contributing guidelines developed by [The Turing Way](https://github.com/the-turing-way/the-turing-way/blob/main/CONTRIBUTING.md#making-a-change-with-a-pull-request). Please read the full guide, especially if you are new to contributing to open source projects. In short, there are four steps to adding changes to this repository:

 1. **Capture the change in an issue**: Comment on an [existing issue](https://github.com/agate-model/Agate.jl/issues) or open a new issue referencing your addition.
 2. **Fork the Repository**: [Fork the Agate repository](https://github.com/agate-model/Agate.jl/fork).
 3. **Make Changes**: Commit often and write good, detailed commit messages (see [this blog](https://chris.beams.io/posts/git-commit/)).
 4. **Open a Pull Request**: Ensure you describe the changes made and what the reviewer should focus on as well as any additional details.

## Setting up your development environment

  - Install [Julia](https://julialang.org/) on your system.

  - Install `git` on your system if it is not already there (install XCode command line tools on
    a Mac or `git bash` on Windows).

  - Login to your GitHub account and make a fork of the
    [Agate repository](https://github.com/agate-model/Agate.jl) by
    clicking the "Fork" button.

  - Clone your fork of the Agate repository (in terminal on Mac/Linux or git shell/
    GUI on Windows) in the location you'd like to keep it.

    ```
    git clone https://github.com/<your-user-name>/Agate.jl.git
    ```

  - Create the development environment by opening Julia via `julia --project` then
    typing in `] instantiate`. This will install all the dependencies in the Project.toml
    file.

  - You can test to make sure Agate works by typing in `] test`. Doing so will run all
    the tests (and this can take a while).

### Code formatting

We follow the [Blue](https://github.com/JuliaDiff/BlueStyle) style guide for Julia.

Install JuliaFormatter 2.14.12, the version used by CI, in your default Julia environment:

```bash
julia -e 'using Pkg; Pkg.activate(); Pkg.add(PackageSpec(name="JuliaFormatter", version=v"2.14.12"))'
```

From the repository root, format the code and Markdown using the repository's `.JuliaFormatter.toml`:

```bash
julia -e 'using Pkg; Pkg.activate(); using JuliaFormatter; format("."; verbose=true)'
```

The formatting check in CI requires the entire repository to be formatted.

### CPU and AD tests

`Pkg.test()` runs the `test/test_*.jl` files independently in parallel with
ParallelTestRunner.jl. The number of workers is selected from the available CPUs
and memory, budgeting 3 GiB per worker for Enzyme-heavy tests.
Use the automatic default on memory-constrained machines;
explicit `--jobs=N` overrides the memory-based limit. For example:

```bash
julia --project=. -e 'using Pkg; Pkg.test()'                          # Automatic parallelism
julia --project=. -e 'using Pkg; Pkg.test(; test_args=`--jobs=1`)'     # Sequential debugging
julia --project=. -e 'using Pkg; Pkg.test(; test_args=`--jobs=4`)'     # Four workers
julia --project=. -e 'using Pkg; Pkg.test(; test_args=`test_enzyme`)'  # One test file
```

### GPU tests

CUDA execution is opt-in because it requires a compatible GPU/toolkit setup.
The lightweight Buildkite smoke test checks generic Agate execution, sinking,
and OceanBioME NPD coupling without running the CPU/AD suite.
Buildkite updates OceanBioME and Oceananigans within Agate's `[compat]` bounds and
prints their resolved versions before running the smoke test.
From the repository root, run:

```bash
JULIA_PKG_PRECOMPILE_AUTO=0 julia --project=test/gpu -e 'using Pkg; Pkg.develop(path=pwd()); Pkg.instantiate(); Pkg.update(["OceanBioME", "Oceananigans"]); Pkg.status(["Agate", "OceanBioME", "Oceananigans"])'
julia --project=test/gpu test/gpu/smoke.jl
```

The default test suite does not load CUDA. To run the full CPU/AD suite *and*
the same GPU checks, use:

```bash
AGATE_TEST_CUDA=1 julia --project=. -e 'using Pkg; Pkg.test()'
```

### Type-parameter naming

Use semantic type-parameter names on persistent domain/runtime structs (for example
`CanonicalProcess{Process, SemanticFacts, BindingRefs}`). Use `T` for one genuinely generic
type, `T1`, `T2`, ... when generic types differ only by position, and `N` for counts or
arities. Reserve `FT` for parameters constrained to floating-point types. Name compile-time
value parameters by their role, such as `Name`, `Index`, or `Sign`.

Your development environment is now ready!

## Benchmarks

To use the external Onyx provider in the grazing-scaling benchmark, from the
repository root run:

```bash
julia --project=benchmark benchmark/setup.jl
julia --project=benchmark benchmark/grazing_scaling.jl --quick
```

The setup develops the local Agate checkout and installs the Onyx Git commit
recorded in `benchmark/setup.jl`.

## Documentation

The documentation build uses the Onyx and FrankenLOBSTER Git commits recorded in
`docs/make.jl`. The docs CI builds from those same source revisions.

Now that you've made your awesome contribution, it's time to tell the world how to use it.
Writing documentation strings is really important to make sure others use your functionality
properly. Didn't write new functions? That's fine, but be sure that the documentation for
the code you touched is still in great shape. It is not uncommon to find some strange wording
or clarification that you can take care of while you are here.

You can preview how the Documentation will look like after merging by building the documentation
locally. From the main directory of your local repository call

```
JULIA_DEBUG=Documenter julia --project=docs/ docs/make.jl
```

and then open `docs/build/index.html` in your favorite browser. Providing the environment variable
`JULIA_DEBUG=Documenter` will provide with more information in the documentation build process and
thus help figuring out a potential bug.

## Credits

_These Contributing Guidelines have been adapted directly from [The Turing Way](https://github.com/the-turing-way/the-turing-way/blob/main/CONTRIBUTING.md) and [OceanBioME](https://github.com/OceanBioME/OceanBioME.jl/blob/main/docs/src/contributing.md)._
