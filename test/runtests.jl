using AxionBackreaction
using AxionBackreaction: build_initial_state, adiabatic_vacuum, epsilon_H, xi,
                         gauge_energy_fraction, hubble_from_friedmann, slowroll_velocity,
                         potential, nmodes
using OrdinaryDiffEq: Tsit5
import SciMLBase
using Test

interp(x, y, x0) = (j = clamp(searchsortedlast(x, x0), 1, length(x) - 1);
                    w = (x0 - x[j]) / (x[j+1] - x[j]); (1 - w) * y[j] + w * y[j+1])

const POT = QuadraticPotential(6e-6)
const STRONG = AxionU1Model(α = 20.0, f = 1.0, potential = POT)

@testset "AxionBackreaction" begin

@testset "potentials and initial conditions" begin
    @test slowroll_initial_field(POT, 60) ≈ sqrt(242)
    @test_throws ArgumentError QuadraticPotential(-1.0)
    @test_throws ArgumentError AxionU1Model(α = 1.0, f = -1.0, potential = POT)

    φ0 = 10.0
    u0, p = build_initial_state(STRONG; φ_in = φ0, N_max = 20.0)
    @test u0[1] == φ0
    @test u0[2] ≈ -2 / φ0                                 # dφ/dN = -V'/V
    H = u0[3] * sqrt(p.V0)
    @test H ≈ hubble_from_friedmann(potential(POT, φ0), u0[2])
    @test xi(u0, p) ≈ STRONG.α / STRONG.f * u0[2] / 2
    @test p.λ == sign(xi(u0, p))
    @test abs(gauge_energy_fraction(u0, p)) < 1e-12      # no gauge field initially
    @test 0 < p.book.n_active < nmodes(p)

    # custom potential reproduces the quadratic one
    custom = CustomPotential(φ -> 0.5 * 36e-12 * φ^2, φ -> 36e-12 * φ)
    uc, pc = build_initial_state(AxionU1Model(α = 20.0, f = 1.0, potential = custom);
                                 φ_in = φ0, N_max = 20.0)
    @test uc ≈ u0
end

@testset "adiabatic vacuum vs exact de Sitter solution" begin
    # Single mode in exact de Sitter with constant ξ. Late-time |B|² is known exactly:
    # |B|² → e^{πξ} sinh(πξ)/(πξ).
    function mode!(du, u, p, N)
        ζ, x0 = p
        x = x0 * exp(-N)
        du[1] = u[3]; du[2] = u[4]
        du[3] = -u[3] - 2x * u[4] + 2ζ * x * u[1]
        du[4] = -u[4] + 2x * u[3] + 2ζ * x * u[2]
    end
    for ζ in (2.0, 4.0)
        x0 = 100ζ
        B, dB = adiabatic_vacuum(ζ, x0, 0.0)
        u0 = [real(B), imag(B), real(dB), imag(dB)]
        Nend = log(x0 / 1e-8)
        prob = SciMLBase.ODEProblem(mode!, u0, (0.0, Nend), (ζ, x0))
        sol = SciMLBase.solve(prob, Tsit5(); callback = SciMLBase.CallbackSet(),
                              saveat = [Nend], save_idxs = 1:4, abstol = 1e-14,
                              reltol = 1e-11, maxiters = 10^7)
        u = sol.u[end]
        exact = exp(π * ζ) * sinh(π * ζ) / (π * ζ)
        @test isapprox(u[1]^2 + u[2]^2, exact; rtol = 1e-3)
    end
end

@testset "no backreaction: standard slow roll" begin
    weak = AxionU1Model(α = 1e-3, f = 1.0, potential = POT)
    sol = run_simulation(weak; φ_in = sqrt(50.0), N_max = 30.0, modes_per_efold = 5,
                         verbose = false)
    # independent cosmic-time integration of the same background gives N_end = 12.788
    @test isapprox(sol.N_end, 12.788; atol = 5e-3)
    @test maximum(abs, sol.Omega_A) < 1e-5   # numerical floor of the constraint
    @test sol.epsilon_H[end] ≈ 1 atol = 1e-3
end

@testset "strong backreaction regression" begin
    φin = slowroll_initial_field(POT, 12)
    sol = run_simulation(STRONG; φ_in = φin, N_max = 30.0, modes_per_efold = 10,
                         verbose = false)
    # Reference: modes_per_efold = 40, activation_factor = 400, reltol = 1e-10; this agrees
    # with the original implementation to ~1e-5.
    @test isapprox(sol.N_end, 15.540; atol = 0.01)
    @test isapprox(interp(sol.N, sol.xi, 11.0), -6.43256; rtol = 2e-3)
    @test isapprox(interp(sol.N, sol.xi, 13.0), -3.84187; rtol = 2e-3)
    @test isapprox(interp(sol.N, sol.xi, 15.0), -7.55888; rtol = 2e-3)
    @test maximum(sol.Omega_A) > 0.1                   # gauge field is dynamically important
    @test minimum(sol.Omega_A) > -1e-8                 # ρ_A ≥ 0
    @test sol.dphi_dt ≈ sol.H .* sol.dphi_dN
    @test sol.xi ≈ STRONG.α / STRONG.f .* sol.dphi_dt ./ (2 .* sol.H)

    # φ → -φ flips the sign of ξ and the evolved helicity, with identical physics
    mirror = run_simulation(STRONG; φ_in = -φin, N_max = 30.0, modes_per_efold = 10,
                            verbose = false)
    @test mirror.N_end ≈ sol.N_end
    @test mirror.xi ≈ -sol.xi

    @testset "CSV output" begin
        dir = mktempdir()
        path = save_csv(joinpath(dir, "run.csv"), sol)
        lines = readlines(path)
        @test lines[1] == "N,phi,dphi_dN,dphi_dt,H,xi,epsilon_H,Omega_A"
        @test length(lines) == length(sol.N) + 1
        row = parse.(Float64, split(lines[2], ','))
        @test row ≈ [sol.N[1], sol.phi[1], sol.dphi_dN[1], sol.dphi_dt[1], sol.H[1],
                     sol.xi[1], sol.epsilon_H[1], sol.Omega_A[1]]
        params = AxionBackreaction.TOML.parsefile(joinpath(dir, "run_parameters.toml"))
        @test params["model"]["alpha"] == 20.0
        @test params["run"]["N_end"] ≈ sol.N_end
    end
end

end
