# `shock_piston`: piston-driven shock into a uniform plasma

A reflecting piston starts at `x_min` and moves to `+x` at `v_piston` into a
uniform, magnetised electron-ion plasma at rest. The compressed plasma ahead of
the piston moves with it, and a shock detaches and runs into the upstream at
about `v_piston * r / (r - 1)`, where `r` is the compression ratio.

This is the same shock as the reflecting-wall setup with inflow `v_in`, seen
from the upstream rest frame. Set `v_piston = v_in` (non-relativistic boost).

With `moving_window = true` the box follows the piston: the empty region
behind the piston is dropped and fresh upstream plasma enters at `x_max` (see
[Moving window](#moving-window)).

| Boundary | Fields                          | Particles |
| -------- | ------------------------------- | --------- |
| `x_min`  | `CONDUCTOR`                     | `REFLECT` (the piston starts here) |
| `x_max`  | `MATCH` to the initial upstream | `REFLECT` (keeps the rest-frame Maxwellian intact) |

The piston itself is `arch::Piston` (from `src/archetypes/piston.h`), applied in
`CustomParticleUpdate`. Nothing special is done to the fields behind the piston.
The empty gap stays nearly field-free, because the frozen-in flux is swept into
the downstream along with the plasma.

## First 1D test (local, `m_i/m_e = 25`, `theta_Bn = 90`, `M_A = 4.5` in the piston frame)

The test used 300 `d_e`, `ppc0 = 64` and ran to `t = 1375/omega_pe` (5.5/`Omega_ci`).

- No particles leak behind the piston.
- The downstream ion velocity is `0.090 c`, equal to `v_piston`.
- The shock speed is `0.1375 c` (`1.53 v_piston`), which gives `M_A = 6.9` in
  the shock frame.
- The compression is `n_d/n_u ≈ B_d/B_0 ≈ 2.9`, the same value the kinematics
  give: `v_s/(v_s - v_p) = 2.90`.
- MHD Rankine-Hugoniot at this `M_A` and `beta = 2` gives `r = 3.35` for
  `gamma = 5/3` and `r = 2.66` for `gamma = 2`. `gamma = 2` is the limit for
  heating only perpendicular to B in a 1D perpendicular shock.
- The front shows the overshoot and reformation expected of a supercritical
  shock.

## First 2D test (local, MPI, same physics)

The test used 120 x 10 `d_e`, `ppc0 = 16`, 4 MPI ranks split along x (rank
edges at x = 30, 60, 90), and ran to `t = 650/omega_pe` (2.6/`Omega_ci`).

- The piston crosses the rank edge at x = 30 with no particles leaking behind
  it, and the total particle number stays exactly conserved.
- The shock trajectory matches the 1D run to within ~0.5 `d_e` (at t = 500,
  `x_sh` = 67.6 in 2D vs 67.3 in 1D). The speed is `1.46 v_piston`, from a short
  3-snapshot fit.
- The compression is about 3 and the downstream `V_x,i` equals `v_piston`.
- The ion phase space shows the reflected-ion foot. With `Bphi = 0` and
  `L_y = 2 d_i`, no transverse rippling develops (spread of the front < 0.4 `d_e`).

## Moving window

With `setup.moving_window = true`, the box moves with the piston.

- Every time the piston has advanced `N_GHOSTS` cells (2 for zigzag and S2, 3
  for S3), `arch::MoveWindow` shifts fields and particles back by that many
  cells. The window trails the piston by `setup.window_lag` cells (default
  `N_GHOSTS + 1 + current_filters`, e.g. 6 for S3 with 2 filter passes). The
  piston starts at `x_min`, as in the fixed box, and once the window moves it
  sits `window_lag` to `window_lag + N_GHOSTS` cells from `x_min`.
- The empty cells behind the piston drop out, and a slab of fresh upstream
  plasma (`N_GHOSTS` cells, at rest, `B0`, `E = 0`) enters at `x_max`.
- The box only has to hold the downstream, which grows as
  `(v_shock - v_piston) t = v_piston t / (r - 1)`, plus an upstream buffer.
  Without the window it has to hold the whole distance the shock travels,
  `v_shock t`, which is 3 times longer for `r = 3`.
- `python params.py --window` sizes the box. `shock_piston_window.toml` (1D,
  80 `d_i`) and `shock_piston_2d_window.toml` (2D, 60 x 10 `d_i`) use it.

The window does not discard shocked plasma. The piston drives the shock, so
the whole downstream between the piston and the shock stays in the box.
Dropping downstream plasma would need an open downstream boundary that keeps
the downstream pressure up; without one, a rarefaction would run into the
shock.

### Details

- **Window lag.** A particle's current reaches up to 2 cells behind it with
  S2/S3 shapes (1 with zigzag), and each filter pass spreads it one cell
  further. At the `CONDUCTOR` boundary at `x_min`, current in the ghost cells is
  dropped and the filter mirrors the first cells. With the piston right at
  `x_min`, Gauss's law then fails in the first `current_filters` cells (by up
  to 1e-2 `n_e0` in the S3 test below; it does not build up, because every
  shift drops those cells), and the plasma at the piston feels the
  conductor's ghost fields. The default lag keeps the plasma and all of its
  current clear of the boundary, and Gauss's law holds to round-off there.
  `window_lag = 0` restores the old behaviour (piston within `N_GHOSTS` cells
  of `x_min`).
- **MATCH layer and refresh at `x_max`.** In the window frame the upstream
  flows through the box at `-v_piston`, so every upstream parcel crosses the
  whole MATCH layer on its way to the shock.
  - The layer damps the electromagnetic fields (`E_y`, `E_z`, `B`) towards the
    upstream state, but not `E_x`. In 1D, `E_x` only carries the plasma's own
    electrostatic fluctuations, and damping it cooled the electrons
    perpendicular to `B` by ~13-15% (zigzag and S3 tests, `ds = 20 d_e`).
  - The cooling that is left (~3%, through `E_z` and `B`) is undone in a band
    at the inner edge of the layer. At every shift, all plasma within
    `setup.refresh_width` of `x_max - ds` gets new momenta from the upstream
    Maxwellian; positions and particle number are unchanged.
  - The default band is 4 shifts wide, or wider if electrons at 3 times their
    thermal speed could cross it between two shifts, so each parcel is
    re-drawn a few times on its way out. `refresh_width = 0.0` turns it off
    (`0` would be read as an integer). A non-zero value without the window
    or a MATCH layer at `x_max` is an error.
  - The band refreshes every particle in it, whatever its velocity. Earlier
    versions refreshed the whole layer at every shift (~30 times per parcel),
    or each particle once as it left; both disturbed the plasma (see the S3
    test below).
  - For `theta_Bn = 90`, `CONDUCTOR` at `x_max` also works and needs no
    refresh, but it reflects waves that run ahead of the shock.
  - Leaving `E_x` (and in 2D most of `E_y`, below) undamped applies to
    fixed-box runs too. The phase B runs and the 2D fixed box below predate
    it, and it only matters within ~`ds` of `x_max`.
  - **2D/3D.** `E_y` (and in 3D `E_z`) also holds the plasma's own electric
    field along y (z), so the layer damps only its mean over y (y and z),
    which never enters `div E`. `B` and, in 2D, `E_z` are damped in full.
    Damping all of `E_y` left every parcel with a frozen background charge (3
    times the charge fluctuation of the upstream plasma), and the electrons
    behind the shock came out up to 3.3% hotter once it reached that plasma.
    With only the y-mean damped, the layer absorbs as well, the frozen charge
    is down to what the `x_max` edge leaves (as in 1D), and the late excess
    to about 1% (see the 2D test below). The mean is over the whole y extent,
    so split the domain along x only.
- **MPI.** The shift equals the ghost-zone width, so ranks can be split along
  x (`decomposition = [-1, 1]`). Split along x only: in 2D/3D the MATCH layer
  at `x_max` damps the mean of `E_y` over the whole y extent, and the pgen
  stops if the domain is split along y or z. The piston always sits in the
  first rank, and the compressed downstream (3-5 `n0`) piles up in the first
  ranks. Size `maxnpart` for that.
- **Restarts.** The window position is a function of time only, and
  checkpoints store the shifted box, so `-continue` works. A restart takes the
  `[setup]` parameters from the checkpoint's `meta-*.toml`, not from the input
  file, so it keeps the run's `window_lag`. The pgen stops with an error if
  the restored box does not sit where `window_lag` puts it. A checkpoint
  written before the lag existed needs `window_lag = 0` added to the
  `[setup]` section of its `meta-*.toml`.
- **Reproducibility.** Runs on more than one thread are not bit-for-bit
  reproducible, with or without the window: entity's dead-particle compaction
  (`RemoveDead`, every `clear_interval` steps and before every particle
  output) orders the particles with an atomic counter, so the deposit sums in
  a different order in every run and two runs drift apart at noise level. On
  one thread, runs are bit-for-bit reproducible.
- **Output.** `X1`, `pX1_s` and the spectra bins are lab-frame (upstream rest
  frame) coordinates, and every snapshot has its own x grid. The plotting
  script handles this; `--frame piston` measures x from the piston instead.
- **Single precision.** The window needs the fix to entity's `ShiftByCells`
  on this branch, which places every box edge on the initial grid. Before it,
  each shift added round-off to the edges, and the cell size the metric
  recomputes from them drifted until a 2D run stopped with `dx2 must be equal
  to dx1 in 2D` (the phase C run on LUMI after 78 shifts, on the last of 8
  ranks of 300 cells; one rank lasts longer). The piston is placed from exact
  cell counts, so it was never affected.
- **First column of a new slab.** The field reset of a new slab starts half a
  cell inside it. It used to start on the cell edge, which single precision
  can round down to the cell before (`ExtentToRange` takes every cell the
  extent touches). The reset then also covered a column that already held
  plasma, and the `E_x` lost there stayed behind as a charge error. How often
  depended on the box and on the number of ranks (share of the shifts up to
  20/`Omega_ci`):

  | box [`d_e`] / cells | S3 (shifts of 3 cells) | zigzag, S1, S2 (2 cells) |
  | --- | --- | --- |
  | 400 / 4000 and 300 / 3000 (the window inputs) | never | 11-15% on one rank, all on more |
  | 480 / 2400 (phase C: S3 on 8 ranks) | 7% on 5-40 ranks, never on one | 19% on one rank, 93% on more |
  | 225 / 1125 (S3 window tests below, one rank) | 17% (65 of 373) | - |

  (Counted with a copy of the single-precision arithmetic. With the fix it finds
  none, in these and in 4000 other boxes.)

  The runs described here and in `RESOLUTION.md` were made before this fix.
  Its checks, on one thread with S3 shapes:

  - Where it never happened, the output is the same as before, bit for bit:
    400 `d_e` / 4000 cells in 1D over 111 shifts, and 150 `d_e` / 1200 x 8 cells
    in 2D over 106 shifts (3.6 million values).
  - In a box of 60 `d_e` / 300 cells from x = 100, where it happened at each of
    the 71 shifts, the particle number is exact as before, and the Gauss
    residual of the plasma that came in with the slabs falls from 0.018 to
    0.010 `n_e0` rms (thermal charge fluctuation: 0.019). In the column that was
    reset by mistake it falls from 0.026 to 0.0045 `n_e0`. The rest comes from
    the `x_max` edge itself (see the S3 test below).

### Test (1D, local, same physics as the 1D test above)

The window run used a 150 `d_e` box; the fixed-box run used 300 `d_e`. Both had
`ppc0 = 64` and ran to `t = 1375/omega_pe`.

| | fixed box | window, no refresh | window + refresh | window, `CONDUCTOR` at `x_max` |
| --- | --- | --- | --- | --- |
| `x_shock` at t = 500 / 1000 / 1375 | 67.3 / 137.5 / 188.1 | 67.4 / 137.2 / 187.6 | 67.5 / 137.0 / 187.7 | 67.4 / 137.2 / 187.5 |
| upstream `n_i/n0` (time average) | 1.00 | 1.00 | 1.000 +- 0.002 | 1.000 +- 0.002 |
| upstream `T_e` reaching the shock | 0.0048 | **0.0042** | 0.0048 | 0.0048 |
| particle number | exact | exact | exact | exact |

- `T_e = 0.0048` is 0.005 read with the `(N-1)/N` bias of the moments.
- "window + refresh" is the earlier refresh (whole layer, every shift, `E_x`
  damped). With the current one (band at the inner edge, `E_x` undamped) the
  same run gives `x_shock` = 67.4 / 136.7 / 187.2 against 67.2 / 137.4 / 187.9
  for the fixed box (both measured the same way: `n_i > 2 n_i0` after 5 `d_e`
  smoothing). The upstream `T_e` reaching the shock matches the fixed box
  exactly. The downstream `T_e` at `t = 1375` is +1.1% above the fixed box,
  against +3.9% with the earlier refresh.
- A restart from the `t = 750` checkpoint reproduces the window position
  exactly and the shock position to within 0.1 `d_e`.
- 2D on 4 MPI ranks (60 x 10 `d_e` window vs 120 x 10 `d_e` fixed box,
  `ppc0 = 16`, to `t = 450`): the shock position agrees with the fixed box to
  within 0.2 `d_e` at every snapshot. At `t = 450`, `n_d/n_u = 2.98` (fixed box
  2.98) and `B_t,d/B_t0 = 2.94` (2.94).
- Particles are conserved to ~1e-5 while they cross the rank boundaries.

### Test with S3 shapes (1D, `window_check.py`)

The phase B run S3 + 2F at 5 cells/`d_e`, `omega_pe/Omega_ce = 20`,
`ppc0 = 128` (`runs/phaseB/s3f2_c5_w20`, 90 `d_i` fixed box), against the same
input in a 45 `d_i` window, all to 10/`Omega_ci` (`runs/windowS3`). Each box was
also run with a second particle realisation (`ppc0 = 130`). The window inputs
are the phase B input with `resolution = [1125]`, `extent = [[0.0, 225.0]]`,
`moving_window = true` and step-based output (fields and stats every 250 steps,
all particles every 5000, so that particle dumps fall on field-output steps for
the Gauss check). Like `shock_compare.py`, `window_check.py` reads a
`meta.json` (the phase B one with the box changed) and a `done` marker in each
run folder.

```bash
python pgens/shock_piston/window_check.py runs/phaseB/s3f2_c5_w20 \
  runs/windowS3/s3f2_c5_w20_{mwb,mwb_p130,mw0}
```

Current window (lag 6, refresh band, `E_x` undamped), both realisations, against
the fixed box:

| | window | second realisation | two fixed boxes |
| --- | --- | --- | --- |
| shock position, mean abs. difference | 0.40 `d_e` | 0.40 `d_e` | 0.45 `d_e` |
| `v_shock`, `n_d`, `B_d`, `T_i,d`, overshoot | within 0.3% | within 0.3% | within 0.4% |
| `T_e,d` near the shock / whole downstream | +0.8% / +0.5% | +0.5% / 0.0% | 0.0% / +0.1% |
| electron tail above 25 `T0` | +1.3% | +3.3% | -0.7% |
| reformation amplitude / overshoot history ε | +6.5% / 0.55 | +7.7% / 0.55 | +4.1% / 0.30 |
| upstream `n_i`, `T_e` reaching the shock | 1.000, -0.2% | 1.001, +0.3% | 0.998, -0.3% |
| particle number | exact (12 of 12 snapshots) | exact | |
| seam (60 to 20 `d_e` below `x_max`): `n_i`, `T_e/T0`, `B_z` | 1.001, 0.974, 1.003 | 0.999, 0.980, 1.001 | `T_e/T0` 0.978 |
| Gauss residual at the piston | ≤ 4e-6 `n_e0` (round-off) | ≤ 5e-6 `n_e0` | |

- **Gauss's law.** `R = div E - F^2 rho` per node, with `rho` deposited from
  all particles with the S3 shape. In the bulk it holds to 1e-4 of the thermal
  charge fluctuation (0.015 `n_e0`) in every run, which also validates the
  check. Plasma that came in through `x_max` carries a frozen residual of
  0.5-0.6 of the charge fluctuation of upstream plasma that never crossed the
  layer (`from x_max` column). Leaving `E_x` undamped did not remove it, so it
  comes from the `x_max` edge itself, at every shift (in 2D it is there
  within the last 2 `d_e`, and one cell column in three carries more of it).
  In 1D it does not show in the shock: `T_e,d` near the shock is +0.2 to
  +1.9% over the fixed box throughout the run, the same before and after the
  shock reaches that plasma (t ≈ 6/`Omega_ci`). With the lag it holds to
  round-off at the piston too (also with a 50-cell lag, and with `CONDUCTOR`
  at `x_max`). With `window_lag = 0`
  (`s3f2_c5_w20_mw0`) it fails at the two nodes next to `x_min` by up to
  1e-2 `n_e0`, because the filter's mirror rule there replaces the free-space
  stencil; that does not build up, because every shift drops those cells.
- **Reformation.** Two window realisations differ from each other by ε = 0.52
  (two fixed boxes: 0.30). At 5 cells/`d_e` and `ppc0 = 128` the overshoot
  history is noisy in any box (`RESOLUTION.md`, phase B, finding 2), so ε
  just above 0.5 is noise.
- **Refresh.** The refresh at `x_max` decides whether the downstream
  electrons stay right late in the run, once the shock reaches plasma that
  went through the MATCH layer (lab `x > 205 d_e`, from `t ~ 6/Omega_ci`):

  | variant | upstream `n_i` | upstream `T_e,perp` | `T_e,d` window / fixed - 1 at `t` = 8.0 / 9.5 |
  | --- | --- | --- | --- |
  | fixed box (two realisations) | 0.998 | 0.97-0.98 | ±0.1% / ±0.1% |
  | **current**: band at the inner edge, `E_x` undamped | 1.000-1.001 | 0.970-0.975 | 0.0 to +0.3% / +0.6 to +0.9% |
  | whole layer re-drawn at every shift, `E_x` damped | 1.000-1.002 | 0.976-0.981 | +1.1 to +1.4% / **+3.5 to +3.8%** |
  | each particle once, as it leaves, `E_x` damped | 1.04 | 0.91 | -1.6 to -0.8% / -0.4 to +0.2% |
  | `CONDUCTOR` at `x_max`, no refresh | 0.999 | 0.99 | 0.0% / +1.1% |

  - **Whole layer re-drawn at every shift.** Each parcel was re-drawn ~30
    times. That raised the transverse field noise upstream (`E_z` 2-3x,
    `E_y` +30%) and heated the shocked electrons.
  - **Once, as each particle leaves.** This selects the particles by their
    motion: they leave because they move outwards. Replacing that biased
    velocity with a fresh draw gives the plasma a net push. It compressed the
    upstream by 4% and left its electrons ~7% cooler perpendicular to `B`,
    because those that gyrate back into the layer are drawn again.
  - **Current band.** It refreshes every particle in a thin band whatever its
    velocity, and leaving `E_x` undamped removes most of the cooling it has to
    correct. Upstream `E_z` (rms, 10-60 `d_e` ahead of the shock, t = 3.5 to
    9.5) is still 1.6x the fixed box (2.6x in energy), against 2-3x before.

### Test in 2D (S3, `window_check.py`)

The S3 window test above in 2D, with `B` along z (`Bphi = 0`) and
`L_y = 2 d_i` (50 cells, periodic): a 45 `d_i` window (1125 x 50 cells)
against a 90 `d_i` fixed box (`s3f2_c5_w20_y10`, 2250 x 50), one realisation
each, to 10/`Omega_ci`. The window ran twice: with a layer that damped all of
`E_y` (`s3f2_c5_w20_y10_mw`), and with the current one, which damps only its
y-mean (`s3f2_c5_w20_y10_mwy`). The inputs are the 1D ones with the y
direction added, `ppc0 = 32` (16 particles per species per cell), and output
every 400 steps (particles every 10000). Each run took 3-5 h on 3-4 threads.
The run folders were outside the repository:

```bash
python pgens/shock_piston/window_check.py window2d/s3f2_c5_w20_y10 \
  window2d/s3f2_c5_w20_y10_mw window2d/s3f2_c5_w20_y10_mwy
```

`window_check.py` compares 2D runs through their y-averages, and adds the
field fluctuations along y (check 5) and Gauss's law without the y-average
(check 4).

| window against fixed box | layer damps `E_y` | layer damps the y-mean of `E_y` (current) |
| --- | --- | --- |
| shock position, mean abs. difference / overshoot history ε | 0.17 `d_e` / 0.15 | 0.19 `d_e` / 0.15 |
| `v_shock`, `n_d`, `B_d`, `T_i,d`, overshoot, reformation amplitude (t ≥ 3) | within 0.3% | within 0.1% |
| reflected ions, foot width (t ≥ 3) | -0.9%, -1.6% | +1.4%, +0.7% |
| `T_e,d` near the shock, t = 3-7 / 7-8 / 8-9 / 9-10 | -0.9 to 0.0% / +1.5% / +2.9% / +3.3% | -0.3 to 0.0% / +0.9% / +1.6% / +0.9% |
| `T_e,d` whole downstream, t = 3-7 / 7-8 / 8-9 / 9-10 | -0.7 to -0.1% / +0.4% / +1.0% / +1.8% | -0.4 to 0.0% / +0.1% / +0.4% / +0.6% |
| particle number | exact (8 of 8 snapshots) | exact (8 of 8) |
| seam (60 to 20 `d_e` below `x_max`): `n_i`, `T_e⊥`, `T_e∥`, `B_z` | 1.001, 0.934, 0.935, 1.001 | 1.000, 0.933, 0.935, 1.000 |
| Gauss residual at the piston | ≤ 1.3e-6 `n_e0` (round-off) | ≤ 8.8e-7 `n_e0` |
| Gauss residual in plasma from `x_max`, y-mean / varying along y (t ≥ 2.5) | 0.40-0.56 / 2.9-3.1 | 0.56-0.58 / 0.57-0.66 |

The last row is in units of the charge fluctuation of upstream plasma that
never crossed the layer.

- **Absorption at `x_max`.** With either layer, nothing piles up in front of
  it and nothing builds up in time, in any field component, either in its
  y-mean or in its part that varies along y. In the current window, the
  energy just in front of the layer (22-50 `d_e` below `x_max`) is 0.99-1.10
  times that further in (80-140 `d_e`; 1.03-1.12 with `E_y` damped). That
  holds for `E_x`, `E_y` and `B_z`, which the waves with `k_y ≠ 0` share, as
  much as for `E_z`, `B_x` and `B_y`; the fixed box has 0.89-1.05. From early
  to late in the run (t = 1-3.7 against 6.5-9.2), the energy in front of the
  layer changes by a factor 0.97-1.06 (0.94-1.00 with `E_y` damped). The
  exception is `B_z` (1.11; 1.16): late in the run that band is only 60-90
  `d_e` ahead of the shock, and `B_z` rises towards the shock in both boxes,
  not towards `x_max`. Inside the layer (3-17 `d_e` below `x_max`), the part
  of `E_x` and `E_y` that varies along y now keeps 0.66-0.80 of the upstream
  energy, against 0.13-0.30 with `E_y` damped.
- **Seam.** The plasma leaving the refresh band matches the upstream: its
  temperatures are those of the inflowing plasma within 0.4% (the moments
  are biased low by (N-1)/N = 0.9375 at 16 particles per cell). Here it is
  the fixed box that is disturbed near `x_max` (`n_i` 0.946, `B_z` 0.948:
  the known boundary effect below).
- **`E_z`.** The window's upstream `E_z` energy is 2.7-3.2x the fixed box's
  over the run, with either layer. The fixed box's `E_z` noise decays as its
  plasma ages (in front of the layer, to 0.16 of its early level by the end),
  while the window keeps taking in fresh plasma, whose noise stays at the
  early level. This does not explain the heating below: it barely changes
  when the heating sets in.
- **Gauss's law, and the heating.** The layer that damped all of `E_y`,
  which in 2D also holds the plasma's own electric field along y, broke
  Gauss's law for the part of `div E` that varies along y. The plasma left
  the layer with a frozen background charge (the same at every snapshot at a
  given lab position) of 3 times the upstream charge fluctuation, and
  screened it with a static density pattern. Once the shock reached this
  plasma (lab `x > 205 d_e`, from t = 6.0), the electrons behind it came out
  up to 3.3% hotter than in the fixed box. Damping only the y-mean of `E_y`
  leaves `div E` alone. The frozen charge then drops to 0.6 of the upstream
  charge fluctuation (20x less power), and the excess to +0.9 to +1.6% near
  the shock and +0.6% for the whole downstream at t = 9-10.
- **What is left.** That residual comes from the `x_max` edge, not the
  layer: it is there within the last 2 `d_e`, does not grow through the
  layer, and one cell column in three carries more of it (it is made at
  every shift of 3 cells). Its y-mean is the 1D residual (0.5-0.6 in both).
  Whether it causes the ~1% that is left late in the run, or that is noise,
  one realisation per box cannot tell: from t = 3 to 7, the downstream
  `T_e` of the two boxes agrees to 0.4%.
- **Electron tail.** The tail above 25 `T0` at t = 10 is 6-7% above the
  fixed box's with either layer, but that follows the shock's reformation
  phase. Over the run, the window's tail differs from the fixed box's by -66%
  to +26% from one spectra output to the next, by the same amount in both
  window runs.
- **What to use.** A 2D window run now matches the fixed box in the shock
  and the upstream throughout. Its downstream electrons match to 0.4% while
  the shock is in plasma that started in the box, and to 1.6% near the shock
  (0.6% over the whole downstream) after. Where the downstream `T_e` late in
  the run matters at the percent level, the fixed box is still the
  reference. Removing the residual from the `x_max` edge would tighten the
  window in 1D too.

## Units and conventions

- Length is in `d_e` and time in `1/omega_pe`, with `c = 1`.
- Species 1 are electrons and species 2 are ions.
- `ppc0` counts both species, so `n_e = n_i = n0/2` and
  `d_e = sqrt(2) * skindepth0`.
- `larmor0 = c / Omega_ce` in `B0`, so `larmor0 = omega_pe / Omega_ce` in `d_e`.
- `temperature = kT_e / (m_e c^2) = (v_th,e / c)^2`, with `v_th = sqrt(kT/m)`.
  `temperature_ratio = T_i / T_e`.

`params.py` turns the physical ratios into input values and checks the
resolution:

```bash
python params.py                          # reproduces shock_piston.toml
python params.py --wpe-wce 1000           # the "realistic" set: v_A = 2e-4 c, v_in = 9e-4 c
python params.py --dim 2 --Ly 20 --theta 75 --mime 100
python params.py --window                 # moving window: box = downstream + --buffer
```

## Why the default `omega_pe/Omega_ce` is 10, not 1000

The reference set (`m_i/m_e = 25`, `beta = 1`, `v_A,i = 2e-4 c`,
`v_in = 9e-4 c`) has `omega_pe/Omega_ce = 1000`. That gives `lambda_D = 7e-4 d_e`
and `1/Omega_ci = 2.5e4 / omega_pe`. An explicit PIC code must roughly resolve
`lambda_D`, so a run would need about 1e4 cells per `d_e` and about 1e7 steps.
That is far too expensive.

The input keeps every dimensionless shock parameter (`m_i/m_e`, `beta_i`,
`beta_e`, `M_A`, `theta_Bn`) and lowers only `omega_pe/Omega_ce`. That raises
`v_A/c` and `v_th/c` by the same factor (to `v_A,i = 0.02 c` and
`v_piston = 0.09 c`). Lengths in `d_e`/`d_i` and times in `1/Omega_ci` do not
change.

## Inputs

| File                   | Setup                                                  |
| ---------------------- | ------------------------------------------------------ |
| `shock_piston.toml`    | 1D, 200 `d_i`, 20/`Omega_ci`, about 1e5 steps          |
| `shock_piston_window.toml` | 1D, moving window, 80 `d_i`, 20/`Omega_ci`          |
| `shock_piston_2d.toml` | 2D, 140 x 10 `d_i`, 15/`Omega_ci`, about 2e8 particles, MPI split along x |
| `shock_piston_2d_window.toml` | 2D, moving window, 60 x 10 `d_i`, 15/`Omega_ci`, 1e8 particles growing to 2e8 |

In 2D, `Bphi = 0` puts B along z, out of the simulation plane, which compares
directly with 1D. `Bphi = 90` puts B in the plane, along y.

The shock in `shock_piston_2d_window.toml` reaches plasma that came in through
`x_max` (lab `x > 280 d_e`) at about 8.5 of its 15/`Omega_ci`. From then on,
the electrons behind it may run up to ~1.6% hot (see "Test in 2D" under Moving
window).

`setup.piston = false` switches the piston off (`piston_velocity` is then not
needed), leaving a uniform plasma at rest. With periodic boundaries this is the
numerical-heating test of phase A in `RESOLUTION.md`; `heating.py` writes those
inputs, runs them and analyses them. `shock_compare.py` does the same for the
phase B shock comparisons, and `window_check.py` checks a 1D moving-window run
against the same shock in a fixed box (see [Moving window](#moving-window)).
`RESOLUTION.md` is the plan and the results of the resolution study (how
coarse the grid can be with Esirkepov S2/S3 shapes).

## Build and run

```bash
cmake -B build -D pgen=shock_piston -D output=ON [-D mpi=ON -D Kokkos_ENABLE_HIP=ON -D Kokkos_ARCH_AMD_GFX90A=ON]
cmake --build build -j
cd runs/<name> && /path/to/build/src/entity.xc -input shock_piston.toml
```

## Plotting: `shock_piston.py`

The script reads the output with the `adios2` python module (`pip install adios2`).
If that module is missing, it uses the `bpls` tool from any ADIOS2 build: on
`PATH`, through `--bpls`, or from `build*/` in this repository. Its only other
dependencies are numpy and matplotlib.

```bash
S=pgens/shock_piston/shock_piston.py; R=runs/test2d/shock_piston_2d
python $S $R info                                   # parameters, M_A, snapshots, variables
python $S $R snap -t 500 -q N_2 Bz Ey T_2           # 2D maps at t = 500 (add --yavg for lines)
python $S $R snap -t all --save frames/snap.png     # one frame per output (for a movie)
python $S $R profiles -q N_2 Bz T_1 A_2 --smooth 10 # y-averaged profiles at several times
python $S $R xt -q N_2 Bz Ey --track --units ion    # x-t diagrams with the shock track
python $S $R xt -q N_2 Bz --frame piston            # x measured from the piston
python $S $R shock                                  # x_shock(t), v_shock, r, M_A (table + plot)
python $S $R phase -t 500 -s 2 1 -p x ux            # phase space (x y ux uy uz E)
python $S $R spectra --xrange 60 90 -t 250 500 700  # E dN/dE in an x-window
```

- `--units ion` puts x in `d_i`, t in `1/Omega_ci`, velocities in `v_A` and
  temperatures in units of their initial value.
- `--frame piston` measures x from the piston (`x - x_piston(t)`), for every
  command that has x on an axis. With a moving window, x-t diagrams are drawn
  on a common grid, and the area outside the box at each time stays blank.
- `--save FILE` writes the figure instead of showing it. Without a display (for
  example on LUMI), the figure is saved to `<command>.png` automatically.
- Quantities: `N_s`, `N`, `B[xyz]`, `B` (=|B|), `E[xyz]`, `J[xyz]`, `V[xyz]_s`,
  `T_s`, `T[xx|yy|zz]_s`, `Tpar_s`, `Tperp_s`, `A_s` (=Tperp/Tpar), or any raw
  output variable such as `fT12_2`.
- Temperatures are computed as `(T^ii - m n V_i^2) / n` from the output moments.
  A Maxwellian with `N` particles per cell reads `(N-1)/N` of its true
  temperature, about 3% low at 32 particles per cell.

## Known boundary effect at `x_max`

Inside the `MATCH` layer, damping the fields also takes energy out of the
plasma at rest there. In the 1D test, electrons in the last ~25 `d_e` cool from
`T_e = 0.005` to about `0.003`, and the density shows a ~20% bump. This stays far
upstream of the shock. Keep the shock at least a few tens of `d_e` away from
the layer, or switch `x_max` to `CONDUCTOR`, which has no damping but reflects
any waves that run ahead of the shock. With a moving window the plasma flows
through the layer instead; see [Moving window](#moving-window) for how this
is handled.

On macOS, also pass `-D CMAKE_DISABLE_FIND_PACKAGE_Kokkos=ON
-D CMAKE_DISABLE_FIND_PACKAGE_adios2=ON` when the libraries are not installed.
Otherwise the repository's own `cmake/kokkosConfig.cmake` is picked up as
`KokkosConfig.cmake`, because the filesystem is case-insensitive.
