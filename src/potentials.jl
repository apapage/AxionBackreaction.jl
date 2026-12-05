# Inflaton potentials. Everything is in reduced-Planck units, M_P = 1:
# the field φ is in units of M_P and V(φ) in units of M_P^4.

"""
    InflatonPotential

Supertype of all inflaton potentials. A concrete potential `P` must implement

    potential(P, φ)             # V(φ)
    potential_derivative(P, φ)  # dV/dφ

with φ in units of the reduced Planck mass and V in units of M_P^4.
"""
abstract type InflatonPotential end

"""
    QuadraticPotential(m)

Chaotic quadratic potential `V(φ) = m² φ² / 2`, with the inflaton mass `m` in units of M_P.
"""
struct QuadraticPotential <: InflatonPotential
    m::Float64
    function QuadraticPotential(m::Real)
        m > 0 || throw(ArgumentError("the inflaton mass m must be positive, got m = $m"))
        return new(Float64(m))
    end
end

potential(P::QuadraticPotential, φ) = P.m^2 * φ^2 / 2
potential_derivative(P::QuadraticPotential, φ) = P.m^2 * φ

"""
    CustomPotential(V, dV)

A user-defined potential given by two functions `V(φ)` and `dV(φ) = V'(φ)`, both in
reduced-Planck units. Example (natural inflation):

```julia
Λ4, F = 1e-10, 7.0
pot = CustomPotential(φ -> Λ4 * (1 + cos(φ / F)), φ -> -Λ4 / F * sin(φ / F))
```
"""
struct CustomPotential{F,G} <: InflatonPotential
    V::F
    dV::G
end

potential(P::CustomPotential, φ) = P.V(φ)
potential_derivative(P::CustomPotential, φ) = P.dV(φ)

"""
    slowroll_initial_field(P::QuadraticPotential, N_e)

Field value (in M_P) from which slow-roll inflation in the quadratic potential lasts
`N_e` e-folds **without** gauge-field backreaction: `φ = sqrt(4 N_e + 2)`.
Strong backreaction typically prolongs inflation by a few e-folds.
"""
slowroll_initial_field(::QuadraticPotential, N_e::Real) = sqrt(4 * N_e + 2)
