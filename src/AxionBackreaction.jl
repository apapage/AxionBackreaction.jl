"""
    AxionBackreaction

Mode-by-mode simulation of axion inflation coupled to a U(1) gauge field, including the
backreaction of the produced gauge field on the inflaton and on the expansion rate. It is
designed for the strong-backreaction regime.

Quick start:

```julia
using AxionBackreaction
pot   = QuadraticPotential(6e-6)
model = AxionU1Model(α = 20.0, f = 1.0, potential = pot)
sol   = run_simulation(model; φ_in = slowroll_initial_field(pot, 60))
save_csv("results/background.csv", sol)
```
"""
module AxionBackreaction

using OrdinaryDiffEq: Tsit5
import SciMLBase
using Printf: @printf
import TOML

export InflatonPotential, QuadraticPotential, CustomPotential, slowroll_initial_field,
       AxionU1Model, run_simulation, build_problem, simulation_callbacks,
       BackreactionSolution, save_csv

const PACKAGE_VERSION =
    VersionNumber(TOML.parsefile(joinpath(@__DIR__, "..", "Project.toml"))["version"])

include("potentials.jl")
include("model.jl")
include("equations.jl")
include("solve.jl")
include("output.jl")

end # module
