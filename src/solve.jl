# Interface to the SciML ODE solvers.

# The condition updates the running thresholds (pure bookkeeping, it does not change the
# right-hand side at the current state) and fires only when new modes must be switched on.
# Firing marks the state as modified, so FSAL integrators recompute their derivative and
# CVODE re-initialises: this only happens at mode activations.
function _activation_condition(u, N, integrator)
    p = integrator.p
    update_bookkeeping!(u, p, N)
    return target_active_modes(p) > p.book.n_active
end

function _activation_affect!(integrator)
    activate_modes!(integrator.u, integrator.p, integrator.t)
    return nothing
end

"""
    simulation_callbacks(; stop_at_end_of_inflation=true, end_time=Ref(NaN))

Callbacks used by [`run_simulation`](@ref): switching on gauge modes as they approach the
tachyonic band and, optionally, stopping when inflation ends (ε_H = 1, recorded in
`end_time`).
"""
function simulation_callbacks(; stop_at_end_of_inflation::Bool=true, end_time=Ref(NaN))
    activation = SciMLBase.DiscreteCallback(_activation_condition, _activation_affect!;
                                            save_positions=(false, false))
    stop_at_end_of_inflation || return SciMLBase.CallbackSet(activation)
    end_of_inflation = SciMLBase.ContinuousCallback(
        (u, N, integrator) -> epsilon_H(u, integrator.p) - 1,
        integrator -> (end_time[] = integrator.t; SciMLBase.terminate!(integrator));
        affect_neg! = nothing)
    return SciMLBase.CallbackSet(activation, end_of_inflation)
end

"""
    build_problem(model; φ_in, N_max=100.0, kwargs...) -> (prob, p)

Construct the `ODEProblem` without solving it, for users who want full control over the
solver (`solve(prob, alg; callback=simulation_callbacks(), ...)`). Keyword arguments are
those of [`build_initial_state`](@ref).
"""
function build_problem(model::AxionU1Model; φ_in::Real, N_max::Real=100.0, kwargs...)
    u0, p = build_initial_state(model; φ_in, N_max, kwargs...)
    return SciMLBase.ODEProblem(rhs!, u0, (0.0, Float64(N_max)), p), p
end

"""
    run_simulation(model; φ_in, kwargs...) -> BackreactionSolution

Evolve the inflaton, the Hubble rate and the gauge-field modes from field value `φ_in`
(in M_P) until the end of inflation (ε_H = 1) or `N_max` e-folds.

# Keyword arguments
- `φ_in`: initial field value in M_P. For the quadratic potential,
  `slowroll_initial_field(potential, 60)` gives 60 e-folds without backreaction.
- `dφdN_in = nothing`: initial velocity dφ/dN. Default: slow-roll attractor `-V'/V`.
- `N_max = 100.0`: maximum number of e-folds.
- `modes_per_efold = 20`: resolution of the uniform grid in ln k.
- `activation_factor = 100.0`: a mode is evolved from k/(aH) = activation_factor·max(ξ, 1);
  before that it sits in the adiabatic vacuum. Larger is more accurate and slower
  (error in ξ ≈ 1e-4 at 100, 5e-4 at 50).
- `first_mode_delay = 1.0`: the first mode of the grid reaches the tachyonic band
  ≈ this many e-folds after the start.
- `stop_at_end_of_inflation = true`: stop when ε_H = 1.
- `save_every = 0.01`: spacing in e-folds of the saved background.
- `alg = Tsit5()`: any SciML ODE algorithm, e.g. `Vern7()`, or
  `CVODE_BDF(linear_solver=:GMRES)` after `using Sundials`.
- `abstol = 1e-10`, `reltol = 1e-8`, `maxiters = 10^8`: solver settings. Any other keyword
  is passed on to `solve`.
- `verbose = true`: print a short summary.
"""
function run_simulation(model::AxionU1Model; φ_in::Real, dφdN_in=nothing,
                        N_max::Real=100.0, modes_per_efold::Real=20,
                        activation_factor::Real=100.0, first_mode_delay::Real=1.0,
                        stop_at_end_of_inflation::Bool=true, save_every::Real=0.01,
                        alg=Tsit5(), abstol::Real=1e-10, reltol::Real=1e-8,
                        maxiters::Integer=10^8, verbose::Bool=true, solve_kwargs...)
    prob, p = build_problem(model; φ_in, dφdN_in, N_max, modes_per_efold,
                            activation_factor, first_mode_delay)
    end_time = Ref(NaN)
    callback = simulation_callbacks(; stop_at_end_of_inflation, end_time)
    saveat = collect(0.0:Float64(save_every):Float64(N_max))

    verbose && @info "AxionBackreaction: starting run" modes = nmodes(p) state_length = length(prob.u0) ξ_in = xi(prob.u0, p)
    elapsed = @elapsed sol = SciMLBase.solve(prob, alg; callback, saveat,
                                             save_idxs=1:BACKGROUND_DIM, abstol, reltol,
                                             maxiters, solve_kwargs...)

    ok = SciMLBase.successful_retcode(sol) || sol.retcode == SciMLBase.ReturnCode.Terminated
    ok || @warn "The ODE solver did not finish successfully" retcode = sol.retcode
    if p.book.min_helicity_xi < 0
        @warn "ξ changed sign during the run (min λξ = $(p.book.min_helicity_xi)). " *
              "Only the helicity amplified at the start is evolved, so results after the " *
              "sign change miss the production of the other helicity."
    end

    result = BackreactionSolution(model, p, sol.t, sol.u, end_time[];
                                  retcode=string(sol.retcode), runtime=elapsed,
                                  settings=Dict{String,Any}(
                                      "phi_in" => Float64(φ_in),
                                      "dphi_dN_in" => Float64(prob.u0[2]),
                                      "N_max" => Float64(N_max),
                                      "modes_per_efold" => Float64(modes_per_efold),
                                      "activation_factor" => Float64(activation_factor),
                                      "first_mode_delay" => Float64(first_mode_delay),
                                      "abstol" => Float64(abstol),
                                      "reltol" => Float64(reltol),
                                      "algorithm" => string(nameof(typeof(alg)))))
    verbose && @info "AxionBackreaction: finished" runtime_s = round(elapsed; digits=2) N_end = result.N_end active_modes = p.book.n_active
    return result
end
