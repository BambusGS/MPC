# Problem 13 – Economic linear MPC and economic nonlinear MPC

Run `P13_main.m` in MATLAB with this folder as the current folder. The folder must sit next to `P12 MPC`, as it does in the repository. The script adds `Functions P13` and `../P12 MPC/Functions P12` to the path itself. CasADi is found through `casadiPath` at the top of the script. A full run takes about 12 min. The figures, `P13_results.txt` and `P13_results.mat` are written to `figures/`.

The controllers use the parameters identified by the ML-PEM in Problem 12. They are read from `P12_results.mat` at one of these places:
- `../P12 MPC/figures`
- `../../Prob 12/figures`
- `../../Prob 12/Latex/figures`

If none of them exists, the Problem 12 identification is repeated with the same data, which adds about 70 s.

## Files (`Functions P13`)
| File | Purpose |
|---|---|
| `p13_parameters.m` | Economic settings: price blocks c(t), minimum levels z_min = [20, 30] cm, back-off 1 cm, input bounds 50–500 cm³/s, horizon N = 30 (5 min), slack and regularization weights. |
| `p13_price.m` | Periodic, piecewise-constant unit pumping cost c(t) [cost/L], assumed known over the horizon. |
| `p13_econ_steady_state.m` | Pump flows and masses that hold the lower levels at a given value. This is the economically optimal steady state and the linearization point of the LEMPC. |
| `p13_eocp_build.m`, `p13_eocp_solve.m` | Economic OCP: pumping cost + exact-penalty soft constraints z ≥ z_min + back-off + small Δu regularization, input bounds, direct multiple shooting in `casadi.Opti`, IPOPT. If a solve fails, the controller applies the shifted previous plan. |
| `p13_closed_loop.m` | Closed loop: SDE plant → CD-EKF (CD-KF for the linear model) → economic or tracking OCP. The disturbance estimate is projected onto d ≥ 0 before it enters the OCP. |
| `p13_metrics.m` | Pumping cost, pumped volume, average price paid, violation of the minimum level (integral, maximum, % of time), input movement and CPU time. |
| `p13_identified_parameters.m` | Loads the Problem 12 estimate, or repeats the PEM. |
| `p13_plot_*.m` | Figures. |

The model, the CD-EKF/CD-KF, the true plant, the noise and the tracking OCP are the Problem 12 functions (`p12_model`, `p12_plant_step`, `p12_ocp_build`, …).

## Controllers compared
- **LEMPC:** linearized model at the economic steady state, CD-KF (the Kalman filter of the linear model), economic OCP. With the linear model the OCP is a convex QP.
- **NEMPC:** nonlinear model, CD-EKF, the same economic OCP.
- **Tracking NMPC:** the Problem 12 NMPC (N = 24, Q = I, S = 5·10⁻⁵ I) with set point z_min + back-off. This is the economically optimal steady state for a constant price, so it represents the usual two-layer operation of steady-state optimization plus tracking MPC.

All three controllers use the integrating disturbance model and the identified parameters. They see the same plant, the same noise realization and the same unmeasured step of −25 cm³/s in the mean of F3 at 35 min. Two price profiles are simulated, with the same price levels in blocks of 10 min and of 2 min.
