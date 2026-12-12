# to build docs from terminal `julia --project=docs docs/make.jl`
import Pkg
Pkg.activate(@__DIR__)
# Pin FrankenLOBSTER until its first General release.
withenv("JULIA_PKG_PRECOMPILE_AUTO" => "0") do
    Pkg.develop(Pkg.PackageSpec(; path=joinpath(@__DIR__, "..")))
    return Pkg.add(
        Pkg.PackageSpec(;
            url="https://github.com/agate-model/FrankenLOBSTER.jl",
            rev="71c43938b369692da44c24050823d9b93508413f",
        ),
    )
end
Pkg.instantiate()

push!(LOAD_PATH, "../src/")
using Documenter, Literate
using DocumenterCitations
using Agate
using Agate: Onyx
using FrankenLOBSTER
using Agate.Library.Light
using OceanBioME
using OceanBioME: Biogeochemistry
using Oceananigans
using Oceananigans.Units
using CairoMakie

# Save Literate figures as separate PNGs rather than embedding them in HTML.
CairoMakie.enable_only_mime!("png")

# Publish the root contributor guide as a documentation page.
contributor_guide = read(joinpath(@__DIR__, "..", "CONTRIBUTING.md"), String)
write(
    joinpath(@__DIR__, "src", "contributing.md"),
    replace(contributor_guide, "](docs/src/" => "]("),
)

# Examples

const EXAMPLES_DIR = joinpath(@__DIR__, "..", "examples")
const OUTPUT_DIR = joinpath(@__DIR__, "src/generated")

const BUILD_COLUMN_EXAMPLE =
    lowercase(get(ENV, "AGATE_DOCS_BUILD_COLUMN", "true")) in ("1", "true", "yes")

configuration_examples = [
    "Size structure" => "size_structure",
    "Predator-prey palatability" => "predator_prey_palatability",
    "Comparing phytoplankton light strategies" => "named_pfts",
    "Allometric parameters" => "allometric_relationships",
    "Saving and replaying model configurations" => "export_model_recipe",
]

simulation_examples = [
    "Onyx in a SciML box model" => "sciml_box_model",
    "FrankenLOBSTER in an OceanBioME box model" => "frankenlobster",
    "1D water column" => "1D_column",
]

diagnostic_examples = ["Recording diagnostics" => "process_diagnostics"]
sensitivity_examples = [
    "Forward-mode AD sensitivity" => "forward_mode_ad_onyx_sensitivity",
    "Reverse-mode AD in a 1D column" => "reverse_mode_ad_column",
]
model_definition_examples = [
    "Derived interaction parameters" => "derived_interaction_parameters",
    "Implementing a custom light response" => "custom_photoinhibition",
    "Implementing a custom temperature response" => "custom_temperature_response",
    "Model with mixotrophy" => "mixotrophy",
    "Model with bacterioplankton" => "detritus_bacteria",
]

example_catalogue = vcat(
    configuration_examples,
    simulation_examples,
    diagnostic_examples,
    sensitivity_examples,
    model_definition_examples,
)

function generated_pages(entries)
    return [title => "generated/$(filename).md" for (title, filename) in entries]
end

function replace_silly_warning(content)
    return replace(
        content,
        r"┌ Warning:.*\s+└ @ JLD2 ~/\.julia/packages/JLD2/.*/reconstructing_datatypes\.jl.*\n" => "",
    )
end

for (_, filename) in example_catalogue
    example_filepath = joinpath(EXAMPLES_DIR, filename * ".jl")

    withenv("JULIA_DEBUG" => "Literate") do
        return Literate.markdown(
            example_filepath,
            OUTPUT_DIR;
            flavor=Literate.DocumenterFlavor(),
            repo_root_url="https://github.com/agate-model/Agate.jl",
            # Avoid JuliaFormatter rewriting NamedTuple literals like `(; x=1)` into invalid syntax.
            format=false,
            execute=!(filename in ("1D_column", "reverse_mode_ad_column")) || BUILD_COLUMN_EXAMPLE,
            postprocess=replace_silly_warning,
        )
    end
end

# Make the shared column configuration available as a reader-facing example.
Literate.markdown(
    joinpath(EXAMPLES_DIR, "column_setup.jl"),
    OUTPUT_DIR;
    flavor=Literate.DocumenterFlavor(),
    repo_root_url="https://github.com/agate-model/Agate.jl",
    format=false,
    execute=false,
    codefence="```julia" => "```",
    credit=false,
)

# Publish the reusable plotting functions as readable Julia source.
Literate.markdown(
    joinpath(EXAMPLES_DIR, "plotting_helpers.jl"),
    OUTPUT_DIR;
    flavor=Literate.DocumenterFlavor(),
    repo_root_url="https://github.com/agate-model/Agate.jl",
    format=false,
    execute=false,
    codefence="```julia" => "```",
    credit=false,
)

bib = CitationBibliography(joinpath(@__DIR__, "src", "references.bib"); style=:authoryear)

makedocs(;
    sitename="Agate.jl",
    plugins=[bib],
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", nothing) == "true",
        size_threshold=1_000_000,
        size_threshold_warn=300_000,
    ),
    modules=[Agate, Onyx, FrankenLOBSTER],
    remotes=Dict(
        pkgdir(FrankenLOBSTER) => (
            Documenter.Remotes.GitHub("agate-model", "FrankenLOBSTER.jl"),
            "71c43938b369692da44c24050823d9b93508413f",
        ),
    ),
    checkdocs=:exports,
    warnonly=[:missing_docs],
    pages=[
        "Home" => "index.md",
        "Using models" => [
            "Quick start" => "quick_start.md",
            "Available models" =>
                ["Onyx" => "onyx.md", "FrankenLOBSTER.jl" => "frankenlobster.md"],
            "Running simulations" => generated_pages(simulation_examples),
            "Idealised 1D column setup" => "generated/column_setup.md",
            "Plotting example results" => "generated/plotting_helpers.md",
            "Configuring existing models" => vcat(
                ["Overview" => "configuring_models.md"],
                generated_pages(configuration_examples),
            ),
            "Diagnostics" => vcat(
                ["Biogeochemical diagnostics" => "biogeochemical_diagnostics.md"],
                generated_pages(diagnostic_examples),
            ),
            "Sensitivity and differentiation" => vcat(
                ["Differentiable modelling" => "differentiation.md"],
                generated_pages(sensitivity_examples),
            ),
        ],
        "Defining models" => vcat(
            [
                "Overview" => "defining_models.md",
                "Scientific model concepts" => "scientific_model_concepts.md",
            ],
            generated_pages(model_definition_examples),
        ),
        "Scientific formulation library" => "library.md",
        "API reference" => "api.md",
        "Developing Agate" => [
            "Contributing" => "contributing.md",
            "Architecture and compiler internals" => "architecture_overview.md",
        ],
        "References" => "references.md",
    ],
)

deploydocs(; repo="https://github.com/agate-model/Agate.jl.git")
