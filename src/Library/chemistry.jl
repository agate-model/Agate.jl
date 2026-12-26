"""Equilibrium binding and scavenging kernels."""
module Chemistry

export free_metal_concentration, particle_scavenging

"""
    free_metal_concentration(total, ligand, stability_constant)

Return the free metal concentration ``F`` in equilibrium with one class of
1:1 binding sites. Total metal ``T`` and total ligand ``L`` use the same
concentration units. The association constant ``K`` has inverse concentration units.

```math
T = F + \\frac{K L F}{1 + K F}.
```

Nonpositive total metal gives zero available metal.
"""
@inline function free_metal_concentration(total, ligand, stability_constant)
    available = max(zero(total), total)
    b = one(stability_constant) + stability_constant * (ligand - available)
    root = sqrt(b * b + 4 * stability_constant * available)
    # Rationalize only the branch where subtracting b would lose precision.
    return b >= zero(b) ? 2 * available / (root + b) : (root - b) / (2 * stability_constant)
end

"""
    particle_scavenging(free, particles, rate, exponent)

Return the removal flux for available metal ``F`` and particle concentration ``P``.

```math
S = k F \\max(P, 0)^n.
```

The coefficient ``k`` has units of inverse time times particle concentration
to the power ``-n``. The exponent ``n`` is positive.
"""
@inline function particle_scavenging(free, particles, rate, exponent)
    abundance = particles > zero(particles) ? particles^exponent : zero(particles)
    return rate * free * abundance
end

end # module
