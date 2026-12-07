"""Remineralization kernels."""

module Remineralization

export linear_remineralization

"""
    linear_remineralization(D, rate)

Return the linear remineralization flux from detritus to dissolved nutrients:

```math
R(D) = rD.
```

`D` is detritus concentration and `r` is the remineralization rate coefficient.
"""
@inline linear_remineralization(D, rate) = rate * D

end # module
