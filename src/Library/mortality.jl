"""Mortality and loss kernels."""

module Mortality

export linear_loss

"""
    linear_loss(P, rate)

Return the linear mortality loss rate:

```math
L(P) = mP.
```

`P` is plankton biomass and `m` is the mortality rate coefficient.
"""
@inline linear_loss(P, rate) = rate * P

end # module
