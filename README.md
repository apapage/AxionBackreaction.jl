# AxionBackreaction.jl

[![CI](https://github.com/apapage/AxionBackreaction.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/apapage/AxionBackreaction.jl/actions/workflows/CI.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24893932.svg)](https://doi.org/10.5281/zenodo.24893932)

A Julia package for **mode-by-mode simulations of axion inflation coupled to a U(1) gauge field**,
including the full backreaction of the produced gauge field on the inflaton and on the
expansion of the Universe. It is built for the **strong-backreaction regime**, where gauge-field
production substantially slows the inflaton and ξ oscillates.

![ξ(N) in quadratic axion inflation with strong backreaction](docs/xi_example.png)

*Output of [`examples/quadratic_strong_backreaction.jl`](examples/quadratic_strong_backreaction.jl):
the instability parameter ξ through 64 e-folds of inflation. Backreaction sets in around N ≈ 58
and makes inflation last ≈ 3 e-folds longer than it would without the gauge field.*

## Model

```math
\mathcal{L} = -\tfrac12(\partial\phi)^2 - V(\phi) - \tfrac14 F_{\mu\nu}F^{\mu\nu}
 - \frac{\alpha}{4f}\,\phi\,F_{\mu\nu}\tilde F^{\mu\nu},
\qquad
\xi \equiv \frac{\alpha\dot\phi}{2fH}.
```

Units are reduced-Planck units, $M_P = 1$. The time variable is the number of e-folds $N$, with
$a(N{=}0) = 1$. The code solves the following system, where $' = d/dN$:

* **Inflaton and Hubble rate.** The gauge-field energy is eliminated with the Friedmann
  constraint, so $\rho_A = 3H^2 - \tfrac12H^2\phi'^2 - V$ obeys the correct energy balance
  automatically:

```math
\phi'' = -(3-\epsilon_H)\,\phi' - \frac{V'(\phi)}{H^2} + \frac{\alpha}{f}\frac{\langle \mathbf E\cdot\mathbf B\rangle}{H^2},
\qquad
H' = -\epsilon_H H,
\qquad
\epsilon_H = 2 - \frac{2V}{3H^2} + \frac{\phi'^2}{6}.
```

* **Gauge modes.** Only the helicity amplified at the start (sign ξ) is evolved; the code warns if ξ changes sign. The vacuum phase is
  factored out, $A(\tau,k) = e^{-ik\tau}B(N)/\sqrt{2k}$, which removes the fast
  sub-horizon oscillation. With $x = k/(aH)$:

```math
B'' = (\epsilon_H - 1)\,B' + 2ix\,B' + 2|\xi| x\,B .
```

* **Backreaction.** The source is summed over modes on a uniform grid in $\ln k$. Only
  modes that have entered the tachyonic band, $x < 2|\xi|$, are included (renormalisation by
  cut-off):

```math
\frac{\alpha}{f}\frac{\langle\mathbf E\cdot\mathbf B\rangle}{H^2}
 = -\,\mathrm{sgn}(\xi)\,\frac{\alpha}{f}\frac{H^2}{4\pi^2}\sum_j \Delta\ln k\; x_j^3\,\mathrm{Re}\big(\bar B_j B_j'\big).
```

* **Mode activation.** A mode is integrated from $x = \kappa\max(|\xi|,1)$ (`activation_factor`
  $\kappa = 100$ by default). Up to that point it sits in the Bunch–Davies vacuum. It is
  switched on with the next-to-leading-order adiabatic solution,
  $B = 1 + (|\xi| + i\xi^2)/(2x)$ and $B'/B = i|\xi| + [(1-\epsilon_H)|\xi| + i\xi^2]/(2x)$.
  This matches the exact de Sitter solution $e^{\pi\xi/2}W_{-i\xi,1/2}(2ik\tau)$ to
  $\mathcal O(x^{-2})$, so no spurious oscillation or amplitude bias is introduced.

The initial state is set self-consistently from the model: $\phi'$ from the slow-roll
attractor ($\phi' = -V'/V$) and $H$ from the Friedmann equation. The momentum grid follows
from the initial ξ and H. The run stops at the end of inflation ($\epsilon_H = 1$).

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/apapage/AxionBackreaction.jl")
```

Requires Julia ≥ 1.10.

## Quick start

```julia
using AxionBackreaction

potential = QuadraticPotential(6e-6)                         # V = m²φ²/2, m in M_P
model     = AxionU1Model(α = 20.0, f = 1.0, potential = potential)
φ_in      = -slowroll_initial_field(potential, 60)           # 60 e-folds without backreaction;
                                                             # starting at φ < 0 gives φ̇ > 0, so ξ > 0

sol = run_simulation(model; φ_in)

sol.N, sol.xi                                                # ξ as a function of e-folds
save_csv("background.csv", sol)                              # φ, φ̇, H, ξ, … vs N
```

The complete example, including the plot of ξ(N), is in
[`examples/quadratic_strong_backreaction.jl`](examples/quadratic_strong_backreaction.jl):

```
julia examples/quadratic_strong_backreaction.jl
```

Other potentials can be supplied as `CustomPotential(V, dV)`. For example, natural inflation:

```julia
Λ4, F = 1e-10, 7.0
pot = CustomPotential(φ -> Λ4 * (1 + cos(φ / F)), φ -> -Λ4 / F * sin(φ / F))
```

## Output

`save_csv` writes one row per saved e-fold, in reduced-Planck units:

| column      | quantity                                   |
|:------------|:-------------------------------------------|
| `N`         | e-folds                                    |
| `phi`       | φ                                          |
| `dphi_dN`   | dφ/dN                                      |
| `dphi_dt`   | φ̇ = H dφ/dN                                |
| `H`         | Hubble rate                                |
| `xi`        | ξ = αφ̇/(2fH)                               |
| `epsilon_H` | −Ḣ/H²                                      |
| `Omega_A`   | ρ_A/(3H²), energy fraction in the gauge field |

All model parameters and solver settings are written next to the CSV as
`<name>_parameters.toml`, so every output file can be reproduced. In Mathematica, read the CSV
with `Import["background.csv", "Data", HeaderLines -> 1]`.

## Options

| keyword | default | meaning |
|:--------|:--------|:--------|
| `φ_in` | — | initial field value (M_P) |
| `dφdN_in` | slow-roll attractor | initial dφ/dN |
| `N_max` | `100.0` | maximum number of e-folds |
| `modes_per_efold` | `20` | resolution of the ln k grid |
| `activation_factor` | `100.0` | modes are evolved from k/(aH) = κ·max(|ξ|,1) |
| `first_mode_delay` | `1.0` | first grid mode becomes tachyonic ≈ this many e-folds after the start |
| `stop_at_end_of_inflation` | `true` | stop at ε_H = 1 |
| `save_every` | `0.01` | output spacing in e-folds |
| `alg` | `Tsit5()` | any SciML ODE algorithm |
| `abstol`, `reltol` | `1e-10`, `1e-8` | solver tolerances |

For full control, `build_problem` returns the `ODEProblem` together with `simulation_callbacks()`.
You can then use any SciML solver, for example `CVODE_BDF(linear_solver = :GMRES)` from
Sundials.jl.

## Accuracy and validation

The test suite (`] test AxionBackreaction`) checks:

* **Mode functions** against the exact de Sitter solution: late-time $|B|^2 \to e^{\pi\xi}\sinh(\pi\xi)/(\pi\xi)$.
* **Weak coupling:** the end of inflation agrees with an independent cosmic-time integration of
  the background.
* **Strong backreaction:** ξ(N) and the end of inflation are checked against a high-resolution
  reference run. That reference agrees with the original research implementation of these
  equations to ~10⁻⁵ in ξ.
* **Symmetry:** the mirror run with φ → −φ gives exactly ξ → −ξ.

Convergence for the strong-backreaction benchmark (relative error in ξ, maximum over the run):
`activation_factor` = 25 / 50 / 100 gives 2×10⁻³ / 5×10⁻⁴ / 10⁻⁴. The result is insensitive to
`modes_per_efold` ≥ 5.

## Citing

If you use this code, please cite the software,

* A. Papageorgiou, *AxionBackreaction.jl: mode-by-mode simulations of strong gauge-field
  backreaction in axion inflation*, Zenodo,
  [doi:10.5281/zenodo.24893932](https://doi.org/10.5281/zenodo.24893932)

(see also GitHub's "Cite this repository" button or [`CITATION.cff`](CITATION.cff)), together
with the paper in which it was developed:

* J. Garcia-Bellido, A. Papageorgiou, M. Peloso, L. Sorbo,
  *A flashing beacon in axion inflation: recurring bursts of gravitational waves in the strong
  backreaction regime*, [arXiv:2303.13425](https://arxiv.org/abs/2303.13425).

The package computes the homogeneous backreaction of the gauge field on the inflaton, as in
this work.

## Author

Alexandros Papageorgiou (Karlsruhe Institute of Technology) ·
[ORCID 0000-0002-2736-3026](https://orcid.org/0000-0002-2736-3026) ·
papageorgiou.hep@gmail.com

## License

MIT, see [LICENSE](LICENSE).
