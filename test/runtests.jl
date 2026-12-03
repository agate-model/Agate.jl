using Agate
using Test

include("test_helpers.jl")
include("diagnostic_extension_helpers.jl")
include("test_layout_indices.jl")
include("test_library.jl")
include("test_components.jl")
include("test_processes.jl")
include("test_quota_authoring.jl")
include("test_quota_compilation.jl")
include("test_process_compilation.jl")
include("test_multistate_process_compilation.jl")
include("test_food_web_compilation.jl")
include("test_direct_model_definition_construction.jl")
include("test_oceanbiome_npd.jl")
include("test_forwarddiff.jl")
include("test_active_parameters.jl")
include("test_enzyme.jl")
include("test_parameters.jl")
include("test_mass_balance.jl")
include("test_introspection.jl")
include("test_recipe_serialization.jl")
include("test_process_diagnostics.jl")
include("test_diagnostic_extensions.jl")
include("test_biogeochemical_fields.jl")

# Optional full-suite GPU coverage for developers. Buildkite runs the smoke test alone.
if lowercase(get(ENV, "AGATE_TEST_CUDA", "0")) in ("1", "true", "yes")
    include("gpu/smoke.jl")
end
