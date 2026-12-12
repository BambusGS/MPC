# Problem 12 – Nonlinear MPC based on stochastic differential equations

Run `P12_main.m` in MATLAB with this folder as the current folder. CasADi must be on the path. Either set `casadiPath` at the top of `P12_main.m` or call `addpath` yourself. The code was tested with CasADi 3.7.2 and 3.8.2 in GNU Octave 8.4, and the same files run in MATLAB. A full run takes about 10 min (about 70 s of it is the PEM). The figures, `P12_results.txt` and `P12_results.mat` are written to `figures/`.

The approach follows the course material in `P12 Modules`:
- the lecture slides *NMPC for the modified 4-tank system* (NMPC_QTS_jbjo_2025),
- the comparison paper *Comparing model-based control strategies for a quadruple tank system: decentralized PID, LMPC, and NMPC* (Sections 2–5),
- the CasADi framework example (multiple shooting with `casadi.Opti`, RK4 integrator, CD-EKF).

## Files
| Part | File | Purpose |
|---|---|---|
| 12.1 | `p12_parameters.m` | True plant (a = 1.2272 cm², A = 380.13 cm², γ = [0.6, 0.7]), operating point u_s = [300, 300], d_s = [50, 100], OU disturbance (a_F = 0.05, σ_F = 5), R = I, Ts = 10 s, CD-EKF tuning. |
| 12.1 | `p12_drift.m`, `p12_steady_state.m` | Mass balances f(x, u, d; p) and the analytic steady state. Both work with numeric and CasADi arguments. |
| 12.1 | `p12_model.m` | Builds the CasADi functions of the continuous-discrete SDE model: the drift, the RK4 integrator `F`, the CD-EKF `ekfPredict`/`ekfFilter` and the PEM step `pemStep`. The options are `'nonlinear'`/`'linear'` dynamics and `'ou'`/`'int'` disturbance models. |
| 12.1 | `p12_plant_step.m`, `p12_simulate_plant.m`, `p12_noise.m` | True stochastic plant, simulated with Euler–Maruyama (dt = 0.1 s). |
| 12.2 | `p12_ekf_run.m` | Runs the CD-EKF (or the CD-KF, for the linear model) on a data set. |
| 12.3 | `p12_pem.m` | ML prediction-error method. The CD-EKF recursion is written as one CasADi graph (`mapaccum`), so IPOPT gets exact derivatives. The standard errors come from the inverse Hessian of V_ML. |
| 12.3 | `p12_simulate_model.m` | Deterministic open-loop predictions of a model with given parameters. |
| 12.4 | `p12_ocp_build.m`, `p12_ocp_solve.m` | Bound-constrained OCP with direct multiple shooting in `casadi.Opti`, solved with IPOPT and warm-started with the shifted solution. |
| 12.5 | `p12_closed_loop.m`, `p12_reference.m` | Closed loop: plant → CD-EKF → OCP → plant. Set-point steps can be announced in advance or not, as in Problem 11. |
| 12.6 | `p12_metrics.m` | IAE, RMSE, peak error and input effort (the same definitions as `computeProblem11Metrics`), plus Σ‖Δu‖² and CPU time. |
| – | `p12_plot_*.m`, `p12_log.m`, `save_fig.m`, `add_title.m` | Figures and logging. |

## Design choices (state them in the report)
- **Disturbance model in the controller.** F3 and F4 are augmented as states and modelled as Brownian motion (`'int'`), following slide 6 and paper Section 3.2. This makes the NMPC offset-free. The disturbance is held constant over the prediction horizon.
- **PEM.** The parameters p = [a1..a4, γ1, γ2] are estimated with the OU disturbance model (the true structure, with mean, rate and σ known from Problem 2) and R = I known. A and g are fixed. The experiment is 2 h of random pump steps (200–400 cm³/s, changed every 5 min), started from steady state. Validation uses a new input sequence and a new noise realization.
- **NMPC/LMPC.** Both use the *identified* parameters. They share the same OCP, tuning and estimator structure; only the model differs. The LMPC uses the model linearized at the operating point, so its CD-EKF is the CD-KF of paper Section 3.3. The tuning is the Problem 11 tuning: N = 24 (4 min), Q = I, S = 5·10⁻⁵ I on Δu, and 50 ≤ u ≤ 500 cm³/s.
- **Scenario A** repeats the Problem 11 scenario: z̄ = [30, 60] cm, an unannounced +35 % step in z̄1 at 10 min, an announced −30 % step in z̄2 at 20 min, and random initial levels and disturbances.
- **Scenario B** covers a wide operating range: z̄ = [30, 60] → [15, 30] at 5 min → [45, 80] at 25 min, all announced in advance, plus an unmeasured +30 cm³/s step in the mean of F3 at 45 min.

## Note
The random-number generators of MATLAB and Octave differ, so the noise realizations, and therefore the numbers, will differ slightly from `figures/P12_results.txt`, which was produced in Octave. The conclusions do not depend on the realization.
