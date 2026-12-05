"""
    BackreactionSolution

Background evolution returned by [`run_simulation`](@ref). All quantities are in
reduced-Planck units (M_P = 1) and sampled on the e-fold grid `N` (a = e^N, a(0) = 1).

| field       | meaning                                         |
|:------------|:------------------------------------------------|
| `N`         | e-folds                                         |
| `phi`       | inflaton φ                                      |
| `dphi_dN`   | dφ/dN                                           |
| `dphi_dt`   | φ̇ = dφ/dt = H dφ/dN                             |
| `H`         | Hubble rate                                     |
| `xi`        | ξ = α φ̇ / (2 f H)                              |
| `epsilon_H` | ε_H = -Ḣ/H²                                     |
| `Omega_A`   | ρ_A / (3H²), fraction of energy in the gauge field |
| `N_end`     | e-fold at which ε_H = 1 (NaN if not reached)    |
| `info`      | model parameters, settings and run information  |
"""
struct BackreactionSolution
    N::Vector{Float64}
    phi::Vector{Float64}
    dphi_dN::Vector{Float64}
    dphi_dt::Vector{Float64}
    H::Vector{Float64}
    xi::Vector{Float64}
    epsilon_H::Vector{Float64}
    Omega_A::Vector{Float64}
    N_end::Float64
    info::Dict{String,Any}
end

function BackreactionSolution(model::AxionU1Model, p::BackreactionParams, ts, us, N_end;
                              retcode::String, runtime::Real,
                              settings::Dict{String,Any})
    N = collect(Float64, ts)
    φ = [u[1] for u in us]
    φN = [u[2] for u in us]
    H̃ = [u[3] for u in us]
    H = H̃ .* sqrt(p.V0)
    ξ = [xi(u, p) for u in us]
    εH = [epsilon_H(u, p) for u in us]
    ΩA = [gauge_energy_fraction(u, p) for u in us]
    info = Dict{String,Any}(
        "model" => Dict{String,Any}("alpha" => model.α, "f" => model.f,
                                    "potential" => potential_description(model.potential)),
        "settings" => settings,
        "run" => Dict{String,Any}("retcode" => retcode, "runtime_seconds" => Float64(runtime),
                                  "N_end" => Float64(N_end),
                                  "n_modes" => nmodes(p), "n_modes_active" => p.book.n_active,
                                  "helicity" => Int(p.λ),
                                  "package_version" => string(PACKAGE_VERSION)))
    return BackreactionSolution(N, φ, φN, H .* φN, H, ξ, εH, ΩA, Float64(N_end), info)
end

potential_description(P::QuadraticPotential) = Dict{String,Any}("type" => "quadratic", "m" => P.m)
potential_description(P::InflatonPotential) = Dict{String,Any}("type" => string(nameof(typeof(P))))

function Base.show(io::IO, ::MIME"text/plain", s::BackreactionSolution)
    println(io, "BackreactionSolution with $(length(s.N)) samples, N ∈ [$(first(s.N)), $(last(s.N))]")
    println(io, "  end of inflation N_end = ", isnan(s.N_end) ? "not reached" : round(s.N_end; digits=4))
    i = argmax(abs.(s.xi))
    println(io, "  max |ξ| = ", round(abs(s.xi[i]); digits=4), " at N = ", round(s.N[i]; digits=3))
    print(io, "  max Ω_A = ", round(maximum(s.Omega_A); sigdigits=4))
end

"""
    save_csv(path, sol::BackreactionSolution; parameters=true)

Write the background evolution to a CSV file with columns
`N, phi, dphi_dN, dphi_dt, H, xi, epsilon_H, Omega_A` (reduced-Planck units, full double
precision). If `parameters` is true, the model parameters and run settings are also written
next to it as `<name>_parameters.toml`, so every output file can be reproduced.

The CSV reads directly into Mathematica (`Import["file.csv", "Data", HeaderLines -> 1]`),
Python (`numpy.loadtxt(..., delimiter=",", skiprows=1)`) or Julia (`CSV.File`).
"""
function save_csv(path::AbstractString, sol::BackreactionSolution; parameters::Bool=true)
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        println(io, "N,phi,dphi_dN,dphi_dt,H,xi,epsilon_H,Omega_A")
        for i in eachindex(sol.N)
            @printf(io, "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    sol.N[i], sol.phi[i], sol.dphi_dN[i], sol.dphi_dt[i], sol.H[i],
                    sol.xi[i], sol.epsilon_H[i], sol.Omega_A[i])
        end
    end
    if parameters
        open(splitext(path)[1] * "_parameters.toml", "w") do io
            TOML.print(io, sol.info; sorted=true)
        end
    end
    return path
end
