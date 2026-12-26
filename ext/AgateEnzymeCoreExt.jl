module AgateEnzymeCoreExt

using Agate.Runtime: _validate_runtime_selection
using EnzymeCore: EnzymeRules

# Validation only reads its inputs and either returns nothing or throws.
# Keep the checks in the primal without differentiating metadata lookups.
EnzymeRules.inactive(::typeof(_validate_runtime_selection), bgc, checked, runtime) = nothing

end
