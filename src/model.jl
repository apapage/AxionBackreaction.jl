"""
    AxionU1Model(; α, f, potential)

Axion inflation with a U(1) gauge field,

    ℒ = -½ (∂φ)² - V(φ) - ¼ F_{μν}F^{μν} - (α / 4f) φ F_{μν} F̃^{μν},

with the decay constant `f` in units of the reduced Planck mass M_P and a dimensionless
coupling `α`. Only the combination `α/f` enters the dynamics. The instability parameter is

    ξ = α φ̇ / (2 f H).

`potential` is any [`InflatonPotential`](@ref), e.g. `QuadraticPotential(6e-6)`.
"""
struct AxionU1Model{P<:InflatonPotential}
    α::Float64
    f::Float64
    potential::P
end

function AxionU1Model(; α::Real, f::Real, potential::InflatonPotential)
    f > 0 || throw(ArgumentError("the decay constant f must be positive, got f = $f"))
    α != 0 || throw(ArgumentError("α = 0 means no gauge-field production"))
    return AxionU1Model(Float64(α), Float64(f), potential)
end

"""Coupling `α/f` in units of 1/M_P."""
coupling(model::AxionU1Model) = model.α / model.f

"""
    slowroll_velocity(potential, φ)

`dφ/dN` on the slow-roll attractor, obtained by dropping `d²φ/dN²` in the Klein-Gordon
equation. With N the number of e-folds this gives exactly `dφ/dN = -V'(φ)/V(φ)`, and the
Friedmann equation then fixes `H² = V / (3 - (dφ/dN)²/2)`.
"""
slowroll_velocity(P::InflatonPotential, φ) = -potential_derivative(P, φ) / potential(P, φ)

"""
    hubble_from_friedmann(V, dφdN)

Hubble rate from the Friedmann constraint with no gauge-field energy:
`3H² = V + H² (dφ/dN)²/2`.
"""
function hubble_from_friedmann(V, dφdN)
    denom = 3 - dφdN^2 / 2
    denom > 0 || throw(ArgumentError("initial kinetic energy too large: (dφ/dN)² = $(dφdN^2) ≥ 6"))
    V > 0 || throw(ArgumentError("the potential must be positive at the initial field value"))
    return sqrt(V / denom)
end
