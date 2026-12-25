# shock_piston: key figures

Figures from the tests described in `../RESOLUTION.md` and `../README.md`.
Physics throughout: m_i/m_e = 25, beta_i = beta_e = 1, theta_Bn = 90 deg (B out
of the plane), M_A = 4.5 in the piston frame (about 7.1 in the shock frame).

## Phase A: numerical heating of a plasma at rest (no shock)

| Figure | Content |
|---|---|
| `phaseA_1d_heating_Te.png` | 1D: electron temperature vs time for Zigzag, S2 and S3 at 10/5/3/2 cells per d_e |
| `phaseA_1d_heating_summary.png` | 1D: heating rate vs dx/lambda_D, and total heating vs cells per d_e |
| `phaseA_2d_heating_Te.png`, `phaseA_2d_heating_summary.png` | the same in 2D (128^2 cells, omega_pe/Omega_ce = 20) |

Result: Zigzag heats steeply once lambda_D is unresolved (perpendicular to B,
with a non-thermal tail); S2 (4 passes) and S3 (2 passes) stay quiet down to
2-3 cells per d_e, also at omega_pe/Omega_ce = 20.

## Phase B: 1D shocks at different resolutions

| Figure | Content |
|---|---|
| `phaseB_shock_compare.png` | shock position, overshoot history, profiles, temperatures and electron spectra for all schemes, omega_pe/Omega_ce = 10 and 20 |

Result: the ion-scale shock is right in every run; downstream electron heating
sets the resolution. Choice: Esirkepov S3, 2 filter passes, 5 cells per d_e
(S2 with 4 passes is a close, cheaper alternative).

## Moving window

| Figure | Content |
|---|---|
| `window_check_1d.png` | 1D window vs fixed box (S3, after the ShiftByCells fix): shock position, Gauss residual, seam at x_max |
| `window_check_2d.png`, `window_fluct_2d.png` | the same in 2D, and the field fluctuations near the MATCH layer |
| `fluct1d_xt_piston_frame.png` | 1D x-t diagrams in the piston frame: no disturbance from the piston reaches the upstream |

## Cutting the downstream

1D runs with 10, 20 and 30 d_i of downstream kept against the same run with all
of it: 30 / Omega_ci (`downstream_cut.py compare`), and longer runs to
60 / Omega_ci (plotted by a script that is with the runs; see `../README.md`).

| Figure | Content |
|---|---|
| `downstream_cut.png` | front position, reformation, plasma velocity behind the front, ion energies, how close ions from the wall come to the front, difference in abs(B) |
| `downstream_cut_maps.png` | difference in abs(B) over distance from the front and time (black line: the wall; white: not compared, before the first cut or where its wave has not come yet); below, for comparison, the full run with other random numbers |
| `downstream_cut_long.png` | the longer runs: ion velocity behind the front with all of the downstream and with 20 and 30 d_i kept (black line: the wall), and how far the front is ahead of the full run |

Result: 10 d_i disturbs the shock (front falls behind, weaker reformation,
fewer energetic ions), 20 d_i hardly; no ion that has been at the wall comes back
to the front. In the longer runs 30 d_i makes the shock 3% slower, while 20 d_i
keeps pace: a train of waves reaches far downstream, and what matters is where in
it the wall sits.

## Phase C: 2D production setup on LUMI

`phaseC_s3_c5_window.toml`: S3, 2 passes, 5 cells per d_e, ppc0 = 64, moving
window, 96 x 10 d_i, 20 / Omega_ci (42.5 min on one LUMI node).

| Figure | Content |
|---|---|
| `phaseC_shock_summary.png` | x-t of B_z, compression vs Rankine-Hugoniot, front structure, temperatures |
| `phaseC_snapshots_density.png` | ion density at t = 2.5, 5, 10, 15, 19.5 / Omega_ci |
| `phaseC_ion_phase_space_snapshots.png` | ion x-u_x phase space at the same times |

Result: shock speed 0.0526 c relative to the piston (1.585 v_p), compression
2.73 (RH with gamma = 2: 2.68), matching the earlier Zigzag run (run01) at
about 3x lower cost per Omega_ci^-1. Downstream electrons still heat with age at
ppc0 = 64; tests show this is particle noise (falls with more particles), not
the grid, the shapes or the window.

Large figures are stored at reduced resolution (1600-1800 px wide).
