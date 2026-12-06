# Strong backreaction in quadratic axion inflation.
#
# Run from the repository root with
#
#     julia examples/quadratic_strong_backreaction.jl
#
# On the first run this sets up a small environment in examples/ (the package itself plus
# Plots.jl). It then evolves ~60 e-folds of inflation, plots ξ(N) and writes the background
# (φ, φ̇, H, ξ, ...) as a function of e-folds to examples/output/.

using Pkg
Pkg.activate(@__DIR__)
let deps = Pkg.project().dependencies
    haskey(deps, "AxionBackreaction") || Pkg.develop(path = joinpath(@__DIR__, ".."))
    haskey(deps, "Plots") || Pkg.add("Plots")
end

using AxionBackreaction
using Plots

# ---------------------------------------------------------------------------------------
# Model (reduced-Planck units, M_P = 1)
# ---------------------------------------------------------------------------------------
m = 6e-6                        # inflaton mass
α = 20.0                        # axion-gauge coupling ...
f = 1.0                         # ... and decay constant: only α/f matters
N_e = 60                        # e-folds of slow roll *without* backreaction

potential = QuadraticPotential(m)
model = AxionU1Model(; α, f, potential)
# Start at negative φ, so the inflaton rolls towards φ = 0 with φ̇ > 0 and, for α > 0,
# ξ = α φ̇ / (2 f H) > 0. (V is symmetric: φ → -φ only flips the sign of ξ.)
φ_in = -slowroll_initial_field(potential, N_e)

# ---------------------------------------------------------------------------------------
# Run (≈10 s on a laptop after compilation)
# ---------------------------------------------------------------------------------------
sol = run_simulation(model; φ_in,
                     N_max = 100.0,          # hard stop; the run ends at ε_H = 1
                     modes_per_efold = 20,   # resolution in ln k
                     activation_factor = 100.0)
display(sol)

# ---------------------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------------------
outdir = joinpath(@__DIR__, "output")
mkpath(outdir)
csv = save_csv(joinpath(outdir, "background.csv"), sol)
println("Background written to $csv (parameters in background_parameters.toml)")

plt = plot(sol.N, sol.xi;
           xlabel = "e-folds  N", ylabel = "ξ",
           title = "Quadratic axion inflation, α/f = $(α / f) M_P⁻¹, m = $m M_P",
           label = "ξ = α φ̇ / (2 f H)", lw = 1.5, legend = :topleft,
           size = (800, 450), dpi = 200, framestyle = :box)
isnan(sol.N_end) || vline!(plt, [sol.N_end]; ls = :dash, color = :gray,
                           label = "end of inflation (ε_H = 1)")
savefig(plt, joinpath(outdir, "xi.png"))
savefig(plt, joinpath(outdir, "xi.pdf"))
println("ξ(N) plotted to $(joinpath(outdir, "xi.png")) and .pdf")

# Zoom on the strong-backreaction phase
zoom = plot(sol.N, sol.xi; xlims = (sol.N[end] - 10, sol.N[end]), xlabel = "e-folds  N",
            ylabel = "ξ", label = "ξ", lw = 1.5, size = (800, 450), dpi = 200,
            framestyle = :box)
savefig(zoom, joinpath(outdir, "xi_zoom.png"))
display(plt)
