using Literate

const EXAMPLES_DIR = joinpath(@__DIR__, "..", "examples")
const OUTPUT_DIR = joinpath(@__DIR__, "src/generated")

# Remove known dependency diagnostics from the published example output.
# Keep other warnings and let execution errors propagate through Literate.
function filter_example_warnings(content)
    content = replace(
        content,
        r"(?m)^WARNING: using IntervalArithmetic\.numtype in module TaylorSeries conflicts with an existing identifier\.\n" => "",
        r"(?m)^┌ Warning: Error requiring `IntervalArithmetic` from `TaylorSeries`\n(?:│[^\n]*\n)*?│[^\n]*UndefVarError: `IntervalBox` not defined[^\n]*\n(?:│[^\n]*\n)*└ @ Requires [^\n]*/require\.jl:\d+\n?" => "",
        r"(?m)^┌ Warning: [^\n]*preprocess_julia_grow_to__[^\n]*Enzyme: Cannot deduce type of load[^\n]*\n(?:│[^\n]*\n)*└ @ LLVM [^\n]*/context\.jl:\d+\n?" => "",
        r"(?m)^┌ Warning:[^\n]*\n(?:│[^\n]*\n)*└ @ JLD2 [^\n]*/reconstructing_datatypes\.jl:\d+\n?" => "",
    )
    # Literate uses four backticks for captured text output.
    return replace(content, r"(?m)^````\n[ \t\n]*````[ \t]*\n" => "")
end

# Literate removes the script-only guard lines but keeps the indentation of their body.
function unindent_example_guards(source)
    guard = r"^if [^\n]*PROGRAM_FILE[^\n]* #src\r?\n.*?^end #src"ms
    return replace(source, guard => block -> Base.unindent(block, 4))
end

function generate_example(filename; execute=true)
    return withenv("JULIA_DEBUG" => "Literate") do
        return Literate.markdown(
            joinpath(EXAMPLES_DIR, filename * ".jl"),
            OUTPUT_DIR;
            flavor=Literate.DocumenterFlavor(),
            repo_root_url="https://github.com/agate-model/Agate.jl",
            # Preserve NamedTuple syntax in the example source.
            format=false,
            execute,
            preprocess=unindent_example_guards,
            postprocess=filter_example_warnings,
        )
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    using CairoMakie
    CairoMakie.enable_only_mime!("png")
    filename = only(ARGS)
    # Keep first-load compilation output out of the executable column pages.
    if endswith(filename, "_ad_column")
        import Agate, CUDA, Reactant
    end
    generate_example(filename)
end
