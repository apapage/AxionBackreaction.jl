# Equations of motion, mode bookkeeping and initial state.
#
# Conventions
# -----------
# * Reduced-Planck units, M_P = 1. Time variable: e-folds N, with a(N=0) = 1.
# * Internally H and comoving momenta are measured in units of sqrt(V0), with
#   V0 = V(φ_in). This keeps every variable O(1) at the start.
#   H̃ = H / sqrt(V0), k̃ = k / sqrt(V0), and x ≡ k/(aH) = k̃ e^{-N} / H̃.
# * Gauge modes, helicity λ = sign(ξ_in) (the amplified one):
#       A_λ(τ, k) = e^{-ikτ} B(N) / sqrt(2k).
#   Factoring out the vacuum phase removes the fast oscillation inside the horizon.
#   B obeys
#       B'' = (ε - 1) B' + 2 i x B' + 2 λξ x B,   (' = d/dN)
#   and the Bunch-Davies vacuum corresponds to B → 1.
# * Background:
#       φ''  = -(3 - ε) φ' - V'(φ)/H² - (α/f) ⟨E·B⟩_ren / H²
#       H'   = -ε H,   ε = 2 - 2V/(3H²) + φ'²/6
#   ε is written using the Friedmann constraint to eliminate the gauge-field energy
#   ρ_A, so ρ_A = 3H² - H²φ'²/2 - V automatically obeys ρ_A' = -4ρ_A - (α/f) φ' ⟨E·B⟩/H.
# * Backreaction: only modes that have crossed the tachyonic threshold x < 2|ξ|
#   (renormalisation by cut-off) contribute:
#       (α/f) ⟨E·B⟩/H² = λ (α/f) V0 H̃² /(4π²) Σ_j Δln k  x_j³ Re(B̄_j B'_j).
#
# State vector layout: u = [φ, φ', H̃, (Re B, Im B, Re B', Im B')_{j=1..Nk}].

const BACKGROUND_DIM = 3

@inline mode_offset(j::Integer) = BACKGROUND_DIM + 4 * (j - 1)

"""
Running bookkeeping of which modes are evolved and which contribute to the backreaction.
Updated only at accepted integrator steps, so the right-hand side is a pure function of
`(u, p, N)` during each step.
"""
mutable struct ModeBookkeeping
    n_active::Int            # modes 1:n_active are evolved (k sorted ascending)
    logk_tachyonic::Float64  # running max of ln(2 λξ a H̃): BA cut-off
    logk_activation::Float64 # running max of ln(x_act a H̃): activation threshold
    min_helicity_xi::Float64 # smallest λξ seen at accepted steps (diagnostic)
end

struct BackreactionParams{P<:InflatonPotential}
    g::Float64                 # α/f  [1/M_P]
    λ::Float64                 # helicity of the evolved gauge field, ±1
    V0::Float64                # potential normalisation, V(φ_in)
    potential::P
    logk::Vector{Float64}      # ln k̃_j, uniformly spaced, ascending
    k::Vector{Float64}         # k̃_j
    Δlnk::Float64
    activation_factor::Float64 # modes are switched on at x = activation_factor * max(λξ, 1)
    book::ModeBookkeeping
end

nmodes(p::BackreactionParams) = length(p.k)

# --- background diagnostics -------------------------------------------------------------

@inline helicity_xi(u, p::BackreactionParams) = p.λ * p.g * u[2] / 2   # λξ (>0 when amplifying)
@inline xi(u, p::BackreactionParams) = p.g * u[2] / 2                  # ξ = α φ̇ /(2 f H)

@inline function epsilon_H(u, p::BackreactionParams)
    Vt = potential(p.potential, u[1]) / p.V0
    return 2 - 2 * Vt / (3 * u[3]^2) + u[2]^2 / 6
end

"""Fraction of the total energy density in the gauge field, ρ_A / (3H²)."""
@inline function gauge_energy_fraction(u, p::BackreactionParams)
    Vt = potential(p.potential, u[1]) / p.V0
    return 1 - u[2]^2 / 6 - Vt / (3 * u[3]^2)
end

@inline function logk_tachyonic_now(u, p::BackreactionParams, N)
    ζ = helicity_xi(u, p)
    return ζ > 0 ? N + log(2 * ζ * u[3]) : -Inf
end

@inline logk_activation_now(u, p::BackreactionParams, N) =
    N + log(p.activation_factor * max(helicity_xi(u, p), one(u[2])) * u[3])

"""
    adiabatic_vacuum(ζ, x, ε) -> (B, dB/dN)

Bunch-Davies mode function for a mode well inside the horizon (x = k/aH ≫ ζ = λξ), to
next-to-leading order in 1/x and up to an irrelevant overall phase:

    B     = 1 + (ζ + i ζ²) / (2x) + O(1/x²)
    B'/B  = i ζ + [(1 - ε) ζ + i ζ²] / (2x) + O(1/x²)

The amplitude is the large-|kτ| expansion of the exact de Sitter solution
e^{πξ/2} W_{-iξ,1/2}(2ikτ); the log-derivative follows from the WKB (Riccati) expansion
of the mode equation. Compared with the naive B = 1, B' = 0 this
(i)  avoids exciting a spurious oscillation e^{2ixN} of amplitude ~ζ in B', and
(ii) removes an O(ζ/x) = O(1/activation_factor) bias in |B|², which otherwise propagates
     into the amplified gauge field and the backreaction.
"""
@inline function adiabatic_vacuum(ζ, x, ε)
    B = complex(1 + ζ / (2x), ζ^2 / (2x))
    s = complex((1 - ε) * ζ / (2x), ζ + ζ^2 / (2x))
    return B, s * B
end

# --- right-hand side ----------------------------------------------------------------------

"""
    rhs!(du, u, p, N)

Right-hand side of the coupled background + gauge-mode system (in-place, allocation free).
"""
function rhs!(du, u, p::BackreactionParams, N)
    @inbounds begin
        φ, φN, H = u[1], u[2], u[3]
        H2 = H * H
        Vt = potential(p.potential, φ) / p.V0
        dVt = potential_derivative(p.potential, φ) / p.V0
        ε = 2 - 2 * Vt / (3 * H2) + φN^2 / 6
        ζ = p.λ * p.g * φN / 2
        εm1 = ε - 1

        n_active = p.book.n_active
        logk_cut = max(p.book.logk_tachyonic, logk_tachyonic_now(u, p, N))
        n_ba = min(searchsortedlast(p.logk, logk_cut), n_active)

        scale = exp(-N) / H     # x_j = k̃_j * scale
        acc = zero(φN)
        for j in 1:n_active
            i = mode_offset(j)
            br, bi, dr, di = u[i+1], u[i+2], u[i+3], u[i+4]
            x = p.k[j] * scale
            du[i+1] = dr
            du[i+2] = di
            du[i+3] = εm1 * dr - 2x * di + 2ζ * x * br
            du[i+4] = εm1 * di + 2x * dr + 2ζ * x * bi
            if j <= n_ba
                acc += x^3 * (br * dr + bi * di)
            end
        end
        for i in (mode_offset(n_active + 1) + 1):length(du)
            du[i] = zero(eltype(du))
        end

        backreaction = p.λ * p.g * p.V0 * H2 / (4π^2) * p.Δlnk * acc
        du[1] = φN
        du[2] = -(3 - ε) * φN - dVt / H2 - backreaction
        du[3] = -ε * H
    end
    return nothing
end

"""
    backreaction_term(u, p, N)

(α/f)⟨E·B⟩/H², the gauge-field source in the equation for d²φ/dN².
"""
function backreaction_term(u, p::BackreactionParams, N)
    H = u[3]
    logk_cut = max(p.book.logk_tachyonic, logk_tachyonic_now(u, p, N))
    n_ba = min(searchsortedlast(p.logk, logk_cut), p.book.n_active)
    scale = exp(-N) / H
    acc = 0.0
    @inbounds for j in 1:n_ba
        i = mode_offset(j)
        x = p.k[j] * scale
        acc += x^3 * (u[i+1] * u[i+3] + u[i+2] * u[i+4])
    end
    return p.λ * p.g * p.V0 * H^2 / (4π^2) * p.Δlnk * acc
end

# --- bookkeeping (called at accepted steps) -------------------------------------------------

"""Update the running thresholds after an accepted step."""
function update_bookkeeping!(u, p::BackreactionParams, N)
    b = p.book
    b.logk_tachyonic = max(b.logk_tachyonic, logk_tachyonic_now(u, p, N))
    b.logk_activation = max(b.logk_activation, logk_activation_now(u, p, N))
    b.min_helicity_xi = min(b.min_helicity_xi, helicity_xi(u, p))
    return nothing
end

"""Number of modes that should be active given the current activation threshold."""
target_active_modes(p::BackreactionParams) = searchsortedlast(p.logk, p.book.logk_activation)

"""
    activate_modes!(u, p, N)

Switch on every mode below the activation threshold, setting it to the adiabatic vacuum
of [`adiabatic_vacuum`](@ref). Returns the number of newly activated modes.
"""
function activate_modes!(u, p::BackreactionParams, N)
    b = p.book
    target = target_active_modes(p)
    target <= b.n_active && return 0
    ζ = helicity_xi(u, p)
    ε = epsilon_H(u, p)
    scale = exp(-N) / u[3]
    @inbounds for j in (b.n_active + 1):target
        i = mode_offset(j)
        B, dB = adiabatic_vacuum(ζ, p.k[j] * scale, ε)
        u[i+1] = real(B)
        u[i+2] = imag(B)
        u[i+3] = real(dB)
        u[i+4] = imag(dB)
    end
    nnew = target - b.n_active
    b.n_active = target
    return nnew
end

# --- set-up ------------------------------------------------------------------------------

"""
    build_initial_state(model; φ_in, dφdN_in, N_max, modes_per_efold, first_mode_delay,
                        activation_factor)

Construct the initial state vector `u0` and parameters `p`.

The comoving momentum grid is uniform in ln k with `modes_per_efold` modes per e-fold.
For a slowly varying ξH, mode k reaches the tachyonic threshold k = 2ξaH at
N ≈ ln(k / 2ξ_in H_in). The grid starts with the mode that does so `first_mode_delay`
e-folds after the start, and extends to modes crossing ~2 e-folds after `N_max`.
Modes not yet active cost almost nothing.
"""
function build_initial_state(model::AxionU1Model; φ_in::Real, dφdN_in=nothing,
                             N_max::Real=100.0, modes_per_efold::Real=20,
                             first_mode_delay::Real=1.0, activation_factor::Real=100.0)
    P = model.potential
    g = coupling(model)
    φ0 = Float64(φ_in)
    φN0 = dφdN_in === nothing ? slowroll_velocity(P, φ0) : Float64(dφdN_in)
    V0 = potential(P, φ0)
    H0 = hubble_from_friedmann(V0, φN0) / sqrt(V0)    # in units of sqrt(V0): O(1)

    ξ0 = g * φN0 / 2
    ξ0 != 0 || throw(ArgumentError("ξ = 0 initially: the inflaton is not rolling"))
    λ = sign(ξ0)
    modes_per_efold > 0 || throw(ArgumentError("modes_per_efold must be positive"))
    activation_factor > 2 ||
        throw(ArgumentError("activation_factor must exceed 2 (modes must start sub-tachyonic)"))

    Δlnk = 1 / Float64(modes_per_efold)
    logk_min = log(2 * max(abs(ξ0), 0.5) * H0) + first_mode_delay
    Nk = ceil(Int, (N_max - first_mode_delay + 2) * modes_per_efold) + 1
    logk = [logk_min + (j - 1) * Δlnk for j in 1:Nk]
    k = exp.(logk)

    book = ModeBookkeeping(0, -Inf, -Inf, abs(ξ0))
    p = BackreactionParams(g, λ, V0, P, logk, k, Δlnk, Float64(activation_factor), book)

    u0 = zeros(BACKGROUND_DIM + 4Nk)
    u0[1], u0[2], u0[3] = φ0, φN0, H0
    for j in 1:Nk
        u0[mode_offset(j)+1] = 1.0     # placeholder; overwritten with the adiabatic vacuum on activation
    end
    update_bookkeeping!(u0, p, 0.0)
    activate_modes!(u0, p, 0.0)
    return u0, p
end
