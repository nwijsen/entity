# `shock_csheet`: piston-driven shock into a current sheet

A reflecting piston drives a shock into an electron-ion plasma at rest, as in
[`shock_piston`](../shock_piston/README.md), but the upstream holds a current sheet,
which the shock runs into and sweeps up.

In short ([tests](#tests)): without the piston the sheet stays in equilibrium for the
12/`Omega_ci` tested. In 1D a shock of `M_A` = 7 crosses it, squeezes it to half its
width and goes on at the same speed; nothing reconnects. In 2D, with B in the plane,
five magnetic islands appear 0.3/`Omega_ci` after the front has reached the null, at
places set by the density ripples behind the front. With a guide field of 0.5 `B0` the
sheet tears later, and five to ten times less flux reconnects. `shock_piston` itself is
not touched: its output is the same, bit for bit. [Proposed next](#a-lumi-sized-run):
96 x 40 `d_i`, `ppc0 = 64`, 20/`Omega_ci`, 2.3 h on one LUMI-G node.

The piston, the moving window, the `MATCH` layer, the refresh band (without
`compensate_stopped_ions`) and the restart guard are those of `shock_piston`; its
README describes them and the tests behind them. The difference is that the
upstream is a function of position (`struct Upstream` in `pgen.hpp`), selected
with `setup.csheet_geometry`:

| `csheet_geometry` | Upstream |
| --- | --- |
| `"facing"` (default) | sheet plane normal along x, so the sheet faces the shock |
| `"none"` | no sheet: the uniform upstream of `shock_piston`, for control runs |

A sheet along x (geometry 2) is not implemented; [the note
below](#geometry-2-a-sheet-along-x-design-note) says what it would take.

## The facing sheet

    B_y(x) = B tanh((x - x_cs) / L),    B_z = Bg,    E = 0
    n(x)   = n0 + n_cs sech^2((x - x_cs) / L)          (both species together)

- `B = Bmag`, and the sign is that of `Bphi`: with `Bphi = 90` the field is `-B`
  between the piston and the sheet and `+B` beyond it. For `+B` at the piston and
  `-B` beyond the sheet set `Bphi = -90`. That is the same physics, mirrored in z
  (test 2 gives the same results with both).
- The background (`n0`, `temperature`, at rest) is that of `shock_piston` and
  fills the whole box. The Harris population (peak density `n_cs`) sits on top
  of it, carries the current `J_z` and is confined by the field.
- There is no field along x. With one, the Harris sheet would not be an
  equilibrium, so the pgen stops unless `Btheta = 90` and `Bphi = +-90`.

### Equilibrium in code units

Units: lengths as in `extent` (`d_e` when `skindepth0 = 0.70710678`), velocities in
`c`, `B` in `B0`, `n` in `n0` (both species), `T` in `m_e c^2`, `J` in `q0 n0 c`, and
`sigma0 = (skindepth0 / larmor0)^2`. The magnetic pressure is then `B^2 sigma0 / 2`
[`n0 m_e c^2`], and Ampere's law for a steady field reads
`dB_y/dx = J_z larmor0 / skindepth0^2`.

1. **Pressure balance.** The background pressure is uniform, so the Harris
   population has to make up for the missing magnetic pressure on its own:

       (n_cs / 2) (T_e,cs + T_i,cs) = sigma0 B^2 / 2
       ->  T_e,cs + T_i,cs = sigma0 B^2 / n_cs

   `temperature_ratio` splits the sum between the species.
2. **Force balance of each species, with E = 0.** A Maxwellian drifting along z
   with `V_s` is a function of the constants of motion, and its density goes as
   `exp(q_s V_s A_z / (larmor0 T_s))` with `A_z = -B L ln cosh((x - x_cs) / L)`.
   That is `sech^2` for

       V_s = 2 T_s,cs larmor0 / (q_s B L)              (q_s = -1, +1)

3. **Ampere's law** asks for `(n_cs / 2) (V_i - V_e) = B skindepth0^2 / (larmor0 L)` at
   the centre. It follows from the first two conditions, so it holds without another
   one.

The background carries no current and feels no net force, and a uniform `B_z` along the
current exerts none either, so both leave the equilibrium exact. The relations are
non-relativistic: they neglect terms of order `V_s^2 / c^2` and `T_e / (m_e c^2)`.

With the defaults (`B = 1`, `n_cs = 1`, `L = 1 d_i = 5 d_e`, `sigma0 = 0.005`):

| | value |
| --- | --- |
| `T_e,cs = T_i,cs` | 0.0025 `m_e c^2`, half the background's |
| `V_i = -V_e` | 0.01 `c` = 0.5 `v_A,i` |
| density at the centre | 2 `n0` |
| total pressure | 0.0075 `n0 m_e c^2` everywhere (0.005 background, 0.0025 field or Harris population) |
| ion gyroradius / `L` (Harris ions, `sqrt(2 T_i / m_i) / Omega_ci`) | 0.7 |

`n_cs` and `L` can be changed freely: a larger `n_cs` gives a colder sheet
(`T_cs` goes as `1 / n_cs`), a smaller `L` faster drifts (as `1 / (n_cs L)`).

The loader of `pgens/reconnection` was the starting point, but it cannot be used
as it is: it computes the drift of the sheet's particles and gives it to none of
them, so its sheet starts without the current that its field needs.

### Where the local upstream is used

| Step | Fields | Particles |
| --- | --- | --- |
| initial state | profile | uniform background + Harris population |
| `MATCH` layer at `x_max` | damped towards the profile at each node | - |
| new window slab | profile | background + Harris population of the slab |
| refresh band | - | new momenta from the local mixture: Harris with probability `n_h / (1 + n_h)`, `n_h = n_cs sech^2(...)`, background otherwise |

The sheet has to start inside the initial box, at least `5 L` from `x_min` and from
`x_max` or the `MATCH` layer there (checked). In normal runs the slab, the `MATCH`
target and the refresh band therefore see the far side of the sheet, `+B` (`-B` for
`Bphi = -90`) and a vanishing Harris density, but they use the profile everywhere
(tested with a sheet that enters through `x_max`).

As in `shock_piston`, the field reset of a new slab starts half a cell inside it, so that
round-off cannot add a column that already holds plasma. On one thread `"none"` gives
the results of `shock_piston` bit for bit.

The boundaries of the shock runs are those of `shock_piston`. At `x_min`, behind the
piston: `CONDUCTOR` for the fields and `REFLECT` for the particles. At `x_max`:
`MATCH` (`ds = 20 d_e`) and `REFLECT`. y is periodic.

## Inputs

All keys of `shock_piston`, plus:

| `[setup]` key | Default | Meaning |
| --- | --- | --- |
| `csheet_geometry` | `"facing"` | `"facing"` or `"none"` |
| `x_cs` | required | centre of the sheet [code units, lab frame] |
| `L` | 1 `d_i` | half-thickness; `d_i = skindepth0 sqrt(2 m_i / m_e)`, of the background |
| `n_cs` | `1.0` | peak density of the Harris population [`n0`, both species] |
| `Bg` | `0.0` | uniform guide field along z [`B0`]; also added to the field of `"none"` |

For the facing sheet `Btheta` must be 90 and `Bphi` 90 or -90, and x cannot be
periodic: a single sheet reverses the field. As everywhere in entity's input,
write real numbers with a decimal point (`5.0`, not `5`).

## Build, run, analyse

The inputs need S3 shapes. From the root of the repository:

```bash
cmake -B build-csheet -D pgen=shock_csheet -D deposit=esirkepov -D shape_order=3 \
      -D precision=single -D output=ON [-D mpi=ON, GPU flags as for shock_piston]
cmake --build build-csheet -j
cd runs/<name> && /path/to/build-csheet/src/entity.xc -input shock_csheet_window.toml
```

The default build runs on one thread. On a laptop add `-D Kokkos_ENABLE_THREADS=ON`
and run with `--kokkos-num-threads=N`. (On macOS, see also the end of
[`shock_piston`'s README](../shock_piston/README.md).)

| Input | Setup |
| --- | --- |
| `csheet_equilibrium.toml` | test 1: 1D, 40 `d_i`, no piston, 12/`Omega_ci` |
| `shock_csheet_window.toml` | test 2: 1D, moving window of 96 `d_i`, sheet at 40 `d_i`, 14.4/`Omega_ci` |
| `shock_csheet_2d_window.toml` | test 3: 2D, window of 28 x 16 `d_i`, sheet at 15 `d_i`, 6.5/`Omega_ci` |

Controls without the sheet are the same inputs with `csheet_geometry = "none"` (and
`Bphi = -90.0` in the shock runs, so that the field at the piston is the same). For the
sheet without the shock, set `piston = false` and `moving_window = false`, and use
`CONDUCTOR` instead of `MATCH` at `x_max`.

`shock_csheet.py` analyses the runs. It uses the reader of `shock_piston.py` and
the Gauss's-law check of `window_check.py`, and needs what they need: numpy,
matplotlib and either the `adios2` module or the `bpls` tool.

```bash
S=pgens/shock_csheet/shock_csheet.py
python $S equilibrium RUN/csheet_equilibrium     [--control ...]  # loaded state, drift, heating
python $S shock       RUN/shock_csheet_window    [--control ...]  # speed, compression, the null, checks
python $S tearing     RUN/shock_csheet_2d_window [--control ...]  # reconnected flux, modes, maps
```

`--control` takes the output folder of the same run without the sheet (`equilibrium`,
`shock`) or of the same sheet without the shock (`tearing`). Each command prints its
tables and writes them, with a figure, next to the output folder (or in `--out`);
`shock` adds the ion phase space (`phase.png`) if the run wrote particles. The reduced
data of the run always stay next to the output, in `profiles.pkl` and `ridge.pkl` (up
to 77 MB here), and are used again until the output changes. The commands of
`shock_piston.py` work on these runs as well (`snap` and `xt`, and `phase` where the
input writes particles, as that of test 2 does). Its `shock` knows nothing of the
sheet, though: it fits a single speed (by default to the second half of the run), puts
the front 5-10 `d_e` too far ahead while it crosses the sheet, and can take a sheet
with `n_cs > 1` for the shock.

## Tests

The tests ran locally, with S3 shapes (`-D deposit=esirkepov -D shape_order=3`), 2
filter passes, 5 cells per `d_e` (test 4: the inputs of `shock_piston`) and the plasma
of `shock_piston`: `m_i/m_e = 25`, `beta_i = beta_e = 1`, `omega_pe/Omega_ce = 10`. So
`1/Omega_ci = 250/omega_pe`, `d_i = 5 d_e`, `v_A,i = 0.02 c`, and the background has
`T0 = 0.005 m_e c^2`. The piston moves at `v_p = 0.09 c`; `M_A` is the shock speed in
the upstream frame over `v_A,i`. The front is the rightmost point where `n_i`, averaged
over y and smoothed over 5 `d_e`, is twice the density loaded there (background and
sheet). The half-width of a swept-up sheet is half the distance between the points on
either side of the null where `|B_y|` reaches tanh(1) = 76% of its first maximum; for a
tanh profile that is its half-width. `n0` counts both species: the undisturbed upstream
holds `n0/2` of ions and `n_e0 = n0/2` of electrons. Ion densities are nevertheless
given relative to the upstream: `n_i/n0 = 1`, or 1 `n0` of ions, is the ion density of
the undisturbed upstream, and columns of ions in `n0 d_e` use the same unit. Times are
given in `1/Omega_ci`.

The figures are in [`figures/`](figures/README.md). The runs themselves, with inputs,
full tables and figures, are in `~/entity_output/shock_csheet/`, the "run folder" below
(its README.md lists them). Most used earlier builds of this pgen, which give the same
values as the final one, bit for bit on one thread. The LUMI reference run
(`shock_piston`, no sheet, 96 x 20 `d_i`, `ppc0 = 64`, 20/`Omega_ci`) is in
`~/entity_output/phaseC_s3_c5_window_bphi90/`.

### 1. Equilibrium (1D, no piston)

`csheet_equilibrium.toml`: the sheet in the middle of a 40 `d_i` box between
conducting, reflecting walls, `ppc0 = 512`, 12/`Omega_ci` (6 min on 4 threads). Figure:
[`figures/equilibrium_1d.png`](figures/equilibrium_1d.png).

**The loaded state** follows the derivation. One step with `ppc0 = 8192`, for the
defaults and for a sheet with everything changed (`Bmag = 1.5`, `Bphi = -90`,
`L = 2.5`, `n_cs = 0.5`, `temperature_ratio = 4`); all values in units of 1e-3, with
statistical errors:

| | defaults: derived | loaded | changed: derived | loaded |
| --- | --- | --- | --- | --- |
| `J_z` of the particles at the centre [`q0 n0 c`] | 10.00 | 9.95 ± 0.11 | -30.00 | -30.07 ± 0.15 |
| drift of the Harris electrons [`c`] | -10.00 | -9.91 ± 0.21 | 24.00 | 24.4 ± 0.6 |
| drift of the Harris ions [`c`] | 10.00 | 10.00 ± 0.04 | -96.00 | -95.9 ± 0.2 |
| `T_e` of the Harris population [`m_e c^2`] | 2.50 | 2.53 ± 0.02 | 4.50 | 4.54 ± 0.08 |
| `T_i` of the Harris population [`m_e c^2`] | 2.50 | 2.50 ± 0.02 | 18.00 | 17.6 ± 0.3 |
| total pressure at the centre [`n0 m_e c^2`] | 7.50 | 7.48 ± 0.03 | 18.13 | 18.00 ± 0.10 |
| total pressure far from the sheet [`n0 m_e c^2`] | 7.50 | 7.47 ± 0.01 | 18.13 | 18.07 ± 0.01 |

The background's `T_e` reads 1.25% low from the first step on, in every run, and
with it the pressure far from the sheet: below `T = 0.5` entity draws
non-relativistic Maxwellian momenta, whose pressure is `n T (1 - 5 T / 2)`.

**It stays in equilibrium** for the 12/`Omega_ci` of the run (averages over the
first and the last 1/`Omega_ci`; the centre is `|x - x_cs| < L/2`):

| | start | end | change |
| --- | --- | --- | --- |
| position of the null | `x_cs` + 0.01 `d_e` | + 0.12 `d_e` | 2% of `L` |
| half-width of `B_y` (tanh fit) | 4.99 `d_e` | 5.02 `d_e` | +0.6% |
| half-width of `n_i` (sech^2 fit) | 5.06 `d_e` | 5.25 `d_e` | +3.8% |
| `n_i` peak above the background | 1.001 `n0` | 0.969 `n0` | -3.2% |
| `B_y` far from the sheet | 0.999 `B0` | 1.001 `B0` | +0.1% |
| `J_z` at the centre, from the fit of `B_y` [`q0 n0 c`] | 0.01002 | 0.00997 | -0.4% |
| current of the particles across the sheet / that of the `B_y` jump | 0.99 | 1.03 | +3.8% (scatter 6.5%) |
| total pressure, centre / far | 0.998 | 0.988 | -1.0% (scatter 1.1%) |
| `T_e/T0`, centre | 0.759 | 0.757 | -0.3% |
| `T_e/T0`, far from the sheet | 0.987 | 0.987 | 0.0% |
| `T_i/T0`, centre | 0.809 | 0.813 | +0.5% |
| `T_i/T0`, far from the sheet | 1.001 | 1.001 | 0.0% |

- The changes of the density profile are not significant: two random loads with
  this `ppc0` differ by ±3.2% in the fitted width and ±2.7% in the peak (Monte
  Carlo). After the first 1/`Omega_ci` the width scatters between 5.03 and 5.31
  `d_e` without a clear trend, and the current sheet itself (`B_y`) keeps its width
  to 1%.
- `T_i` at the centre reads higher than `T_e` because it includes the drift between
  the Harris and the background ions: 0.80 and 0.76 `T0` are expected.
- The plasma far from the sheet heats as little as the same box without a sheet
  (`T_e` 0.00%, `T_i` +0.02% in 12/`Omega_ci`).
- The null moves by at most 0.18 `d_e` (at t = 8/`Omega_ci`). The net momentum of a
  random load, about 1e-4 `c` for the ions in the sheet, is enough for that.
- A second run with a guide field (`Bg = 0.5`), the field reversed (`Bphi = -90`) and
  `ppc0 = 128` holds as well: position +0.09 `d_e`, widths -2.6% (`B_y`) and +3.8%
  (`n_i`). `T_e` at the centre rises by 3.8%, only across the guide field; far from the
  sheet it does not change. Without the guide field the rise is 1.1% at the same
  `ppc0`. The cause is not known.
- In 2D with few particles the density profile spreads slowly. With `ppc0 = 16` (the
  control of test 3) it is 3.0% wider after 4/`Omega_ci` and 5.2% after 6.4, and `T_e`
  at the centre is up by 1.9% and 3.1%. With `ppc0 = 64`, in a box of 20 instead of 80
  `d_e` along y, the width grows by 0.5% and `T_e` by 0.9% in 4/`Omega_ci`. The smaller
  box is not the reason: strips of 20 `d_e` of the first run widen by 2.2-3.6%. `B_y`
  keeps its width to 0.6%.

### 2. The shock runs into the sheet (1D)

`shock_csheet_window.toml`: a 96 `d_i` window, the sheet at `x_cs = 40 d_i`,
`ppc0 = 128`, to 14.4/`Omega_ci` (last output at 14.3; 15 min on 4 threads). The
control is the same run without the sheet (`csheet_geometry = "none"`, `Bphi = -90`).
Figure: [`figures/shock_1d.png`](figures/shock_1d.png).

The front is in the sheet (`x_cs` ± 2 `L`) from t = 5.6 to 6.3/`Omega_ci`:

| | with the sheet | control |
| --- | --- | --- |
| shock speed before (t = 2 to 5.4) | 0.1406 ± 0.0013 `c` = 1.56 `v_p`, `M_A` = 7.0 | 0.1407 ± 0.0013 `c` |
| shock speed after (t = 7.3 to 14.3) | 0.1425 ± 0.0019 `c` = 1.58 `v_p`, `M_A` = 7.1 | 0.1441 ± 0.0009 `c` |
| `n_i/n0` = `B/B0` between piston and null / between null and shock | 2.79 / 2.88 | 2.82 / 2.92 |
| `T_i/T0` there | 12.9 / 11.8 | 12.5 / 12.4 |
| `T_e/T0` there | 2.75 / 2.78 | 2.76 / 2.43 |

(Speeds: line fits, errors from the scatter of the front about the line. Downstream
values: averages over t = 8.4 to 14.3/`Omega_ci`; for the control, at the same
distances from the piston.)

- **The shock survives the sheet**, and its mean speed does not change: at the end
  of the run, 300 `d_e` beyond the sheet, the front is within 1 `d_e` of the
  control's. In between it falls 3 `d_e` behind the control while it crosses, runs 5
  `d_e` ahead of it at t = 10 and is 4.6 `d_e` behind at 12.3. That is not noise: the
  run and its control start from the same random load and agree to 0.1 `d_e` before
  the sheet, and a second run with the field reversed (`Bphi = -90`, so other
  particle orbits) repeats it to 0.3 `d_e` rms. The sheet shifts the cycle in which
  the front reforms (about 5/`Omega_ci`) and makes it stronger: the front swings 2.5
  `d_e` (rms) about its mean motion, 1.0 in the control. A line fit over
  3/`Omega_ci` therefore misses the mean speed by up to 9% (control: 4%).
- **Compression.** `n_i` and `B` stay proportional on both sides of the null, and their
  averages equal those of the control within 2%. Averages over 1/`Omega_ci` differ from
  the control's by up to 10% behind the null and 20% ahead of it, up and down with the
  cycle of the front.
- **The electrons between the null and the shock are hotter** than in the control, for
  both signs of the field and at all times from t = 8/`Omega_ci` on: by 14% on average
  (3 to 22% in single outputs), but by only 8% at the end of the run.
- **The null** is swept up and moves with the downstream plasma (1.04 ± 0.10 `v_p`),
  15.6 `d_i` ahead of the piston at the end. The field reversal is squeezed from a
  half-width of 4.9 to 2.6 `d_e` (mean profile around the null). In gyroradii of the
  ions (`T_i` at the null, `B` next to it) that is from 1.1 to 0.5. The current splits
  into two peaks, 2 `d_e` to either side of the null, each 5 to 6 times the loaded one.
  The density at the null goes from 2.0 to 3.5 ± 0.5 `n0`, `T_i` from 0.8 to 9.3 `T0`
  and `T_e` from 0.8 to 1.8 `T0`: denser than the plasma around it, though less
  compressed, and colder.
- **Nothing reconnects**, and nothing can in 1D: flux can only be annihilated at the
  null. This destroys 0.78 ± 0.10 `B0 d_e`, for both signs of the field, of the 196.5
  loaded between the piston and the null: 70% of it while the front crosses, the rest
  in the next 1/`Omega_ci`.
- **A burst of ions leaves ahead of the shock.** While the front crosses, ions
  reflected on the near side pass the null and gyrate the other way beyond it, which
  sends them forward. (Their canonical momentum along z tells how far from the centre
  of the sheet they started, 15-50 `d_e`, but not on which side. Most are already ahead
  of the front when it is 11 `d_e` past the centre, before it has met any plasma from
  15 `d_e` beyond it, so they come from the near side.) The ions ahead of the front
  with `u_x > 0.8 v_p` go from about 1 to 7.4 `n0 d_e` and reach 34 `d_e` (7 `d_i`)
  ahead of it, against 6-13 `d_e` in the control
  ([`figures/shock_1d_ions.png`](figures/shock_1d_ions.png)). At t = 9/`Omega_ci` the
  burst is over and the foot nearly empty; at 10 it is back to normal.
- **Checks.** The particle number is exact in all 16 particle outputs, and the sheet
  adds 3207 particles per species (derived: 3200). In the plasma that was never in the
  `MATCH` layer Gauss's law holds to 1e-4 of the thermal charge fluctuation, and near
  the piston to 7e-6 `n_e0`, also while the sheet passes (first output: 2e-3 and 2e-4).
  The plasma that comes in through `x_max` has, 20-60 `d_e` below it, `n_i` 1.002,
  `T_e` 0.989, `T_i` 0.996 and `B_y` 1.002 of the nominal upstream values (the
  undisturbed upstream reads `T_e` = 0.98-0.99 as well, see test 1). It carries the
  known frozen charge of the window (0.4-0.5 of the thermal fluctuation, see
  `shock_piston`'s README).

### 3. Does the swept-up sheet tear? (small 2D)

`shock_csheet_2d_window.toml`: B in the simulation plane, a window of 28 x 16
`d_i`, the sheet at `x_cs = 15 d_i`, `ppc0 = 16`, to 6.5/`Omega_ci` (last output at 6.4;
3 h on 6 threads, with other jobs on the laptop). The control is the same sheet without
the shock (`piston = false`, a fixed box of 12 x 16 `d_i`).

**Size.** With isotropic temperatures, tearing needs `k w < 1` (`w`: half-width of the
sheet) and grows fastest near `k w = 0.5`. In 1D the shock squeezes the sheet to `w` =
2.6 `d_e` (test 2), so the fastest wavelength is about 33 `d_e` = 6.6 `d_i`, and
`L_y = 16 d_i` holds two to three of them. The front enters the sheet (`x_cs - 2 L`) at
t = 1.9/`Omega_ci`, while the shock is still forming (in 1D it slows down from 0.16 to
0.11-0.12 `c` at t = 1.5-2.5, before it settles at 0.14 `c`). It reaches the null,
which has moved 3 `d_e` ahead by then, at t = 2.46 and leaves the sheet (`x_cs + 2 L`)
at 2.6. That leaves 4/`Omega_ci` to follow the sheet, or 11 in units of `1/Omega_ci` in
the compressed field.

**Yes, it reconnects**: the reconnected flux rises above the noise just before the
front reaches the null, and magnetic islands stand out as it leaves the sheet, one
after t = 2.6 and five by 2.75 ([`figures/tearing_2d.png`](figures/tearing_2d.png); its
maps show them at t = 4.5 and 6.4, and its grey bands mark the time when the front is
in the sheet).

| t [1/`Omega_ci`] | reconnected flux [`B0 d_e`]: mean (largest) | without the shock | islands (mean) | their mean width [`d_e`] |
| --- | --- | --- | --- | --- |
| before the front enters the sheet, < 1.9 | 0.08 (0.14) | 0.09 | 0 | - |
| front in the sheet, 1.9-2.6 | 0.14 (0.24) | 0.10 | 0 | - |
| 2.6-3.9 | 1.4 (2.8) | 0.10 | 5.1 | 3.7 |
| 3.9-5.2 | 5.8 (6.9) | 0.11 | 5.2 | 5.8 |
| 5.2-6.4 | 5.4 (6.0) | 0.10 | 4.4 | 5.5 |

(Reconnected flux: the largest flux function at an O-point less the smallest at an
X-point, over the whole null line; mean and largest value within the time interval.
Islands: with more than 0.3 `B0 d_e`, three times the noise, between the O-point and
the higher of its two X-points. Width: across the sheet, of the field lines that close
around the O-point.)

- **Islands, not waves.** They stay in place along y, and field lines traced around the
  O-points close. Apart from about 0.4 `B0 d_e` that the whole null line loses while
  the front crosses the sheet, flux is lost at the X-points only.
- **They merge.** Six islands form (by t = 3.5), five are left at t = 4.3 and four at
  5.7. The flux peaks at 6.9 `B0 d_e` (t = 4.9) and then falls to 4.9: the islands on
  either side of the two X-points that are strongest at that time (y = -5.5 and 6.9
  `d_i`) begin to merge too, and these X-points give back more than half of their flux.
- **Rate.** At its fastest (t = 4.2) the flux grows by 0.031 `B0 c`, or 0.3 `v_A B` with
  the mean field and density 1-2 `d_i` from the null. That is a burst at two of the
  X-points; from t = 2.7 to 3.9 it is about 4 times slower on average (2 to 8 times).
- **Checks.** Two more analyses of the raw output, with their own code, find the same
  islands and the same flux (within 2% from t = 3 on). Continued from its checkpoint at
  t = 3.2, the run gives the same flux within 2% up to t = 5.2.
- **Another random seed** (to t = 4.2). The sheet tears again, with its islands at
  other places: two at t = 2.75, five at 2.85 and seven at 3.8. The flux is 65-85% of
  that in test 3 until t = 3.9 and 90-100% from then on.

**What makes it tear? The shock front starts it.** The first five islands are 2.0-2.3
`d_i` from their nearest neighbours (`k w` ~ 1.5; two of the five gaps are twice as
wide), where an isotropic Harris sheet at rest is stable. Two things could make it tear
all the same: the ripples of the front (the density just behind it varies along B, with
a wavelength of 2.1 `d_i`), or the anisotropy it leaves behind, since it heats the ions
mainly across B. Around the null `T_i` across B (mean of `T_x` and `T_z`) is 15-19
times that along B (`T_y`) while the front passes and just after (t = 2.3-2.8), 4 times
at t = 4.1 and 1.3 times at the end. Such an anisotropy is known to make tearing much
faster (Chen & Palmadesso 1984,
[doi:10.1063/1.864727](https://doi.org/10.1063/1.864727)). More runs test the two
separately, each case once
([`figures/tearing_origin.png`](figures/tearing_origin.png)):

- *Shock, `T_y` = `T_z`*: test 3 again, but from t = 1.9 on, before the front reaches
  the null, `T_y` is set to `T_z` every 100 steps, for both species and within 10 `d_e`
  of the null. The front and the squeezing of the sheet are those of test 3 throughout
  the crossing, the ripples until t = 2.3. `T_x` is left alone; around the null it is
  mostly ions streaming through each other. The change also heats the plasma, by 10% of
  the energy of all particles until t = 2.8. (The run starts again from t = 0 with the
  same particles as test 3, hence the same ripples. Round-off on several threads lets
  the particle noise of the two drift apart, so in the figure its curve differs a
  little from test 3 before t = 1.9 already.)
- *At rest*: no piston, but a sheet that is squeezed from the start, in a box of 8 x 16
  `d_i`. It has about the half-width of the swept-up sheet after the crossing (2.7
  `d_e`) and the mean of its two sides in field (2.9 `B0`), density (2.8 `n0`) and
  electron temperature across B (2.5 `T0`); its ions are colder, 12 `T0` across B
  against 16. In one run both species are as hot along B, in another the ions are 10
  and the electrons 1.8 times colder along B. Three more (right panel of the figure)
  have a weaker anisotropy or only one anisotropic species. (In test 3 the two sides
  are unequal: averaged over t = 2.6-3.3 about 4 `n0` and 4 `B0` towards the piston,
  1.7 `n0` and 1.6 `B0` towards the shock. The difference then swings back and forth
  until it is gone at t = 5.5.)

| 1/`Omega_ci` since the front reached the null (t = 2.46), or since the start | shock: test 3 | shock, `T_y` = `T_z` | at rest, hotter across B | at rest, isotropic |
| --- | --- | --- | --- | --- |
| 0.4 | 0.72 (5) | 0.99 (5) | 0.37 (1) | 0.16 (0) |
| 0.8 | 1.17 (5) | 2.56 (6) | 0.71 (8) | 0.20 (0) |
| 1.5 | 3.35 (6) | 6.32 (6) | 1.65 (10) | 0.21 (0) |
| 2.5 | 6.51 (5) | 12.37 (5) | 3.46 (6) | 0.22 (0) |
| 3.9 | 4.96 (4) | - | 7.69 (6) | 0.22 (0) |

(Reconnected flux [`B0 d_e`], averaged over 0.3/`Omega_ci`, and number of islands. The
run with `T_y` = `T_z` ends at t = 5.2. In the sheets at rest the noise is 0.2
`B0 d_e`, so the least flux that counts as an island, 0.3 `B0 d_e`, is only 1.5 times
the noise there.)

- **With the front, `T_z` > `T_y` is not needed.** Five islands appear at the same time
  as in test 3, and at t = 3.5 both runs have the same six X-points, to within 1 `d_e`.
  Not all of the anisotropy is gone: `T_x` is still 3-6 times `T_y` at the null (t =
  2.4-3.2), and what these ion streams contribute is open.
- **Its ripples set the places.** X-points form where the plasma behind the front is
  densest when it reaches the sheet: along y, that density (t = 1.9) and the flux
  function at the null (t = 3.2), which is lowest at the X-points, correlate at -0.7.
  Shifted against each other they give ±0.25 (rms), the level of chance. The flux
  function of the sheet, averaged over the time before the shock (t < 1.75), foretells
  nothing (0.0). With another random seed the ripples and the X-points lie elsewhere
  and still correlate, at -0.6 (chance: ±0.2). At t = 1.9-2.0 the ripples are 0.16-0.20
  `n0` rms (0.13-0.15 with the other seed), 4-8 times the particle noise. The LUMI
  reference run, with four times as many particles per cell, has them at that time too:
  2.2 `d_i` long and 0.12 `n0` rms, 10 times its noise. (Rms: wavelengths above 1
  `d_i`, over the 8 `d_e` behind the front.)
- **On a sheet at rest the anisotropy is enough, too.** The isotropic sheet does not
  reconnect in the 4/`Omega_ci` of the run, although two to three of the wavelengths
  that should grow fastest fit in the box. The anisotropic one tears within
  1/`Omega_ci` and has about half the flux of test 3 at each time up to 2.5/`Omega_ci`,
  so the anisotropy may well carry part of the later growth in test 3; how much is
  open. With ions 5 and electrons 1.7 times hotter across B it is slower (2.0 `B0 d_e`
  after 3/`Omega_ci` instead of 4.9), and one species alone gives little: after
  1.5/`Omega_ci` 0.50 `B0 d_e` with only the ions hotter across B and 0.40 with only
  the electrons, against 1.65 with both.
- **With `T_y` = `T_z` it grows faster because the pressure along B is higher**, 3-6
  times that in test 3. It drives the plasma along the sheet out of the dense spots,
  where the X-points form: at t = 2.34 the plasma leaves them at 1.0e-3 `c`, in test 3
  at 0.25e-3 `c`. So this run shows that the front can make the sheet tear without
  `T_z` > `T_y`, but not whether, or how fast, it would do so without this push as
  well. In one more run `T_y` is set to `T_z` only from t = 3.2 on (dashed orange
  curve), when the islands are the dense spots. There the same pressure drives the
  plasma back to the X-points: the flux rises for another 0.3/`Omega_ci`, stands still
  at 2 `B0 d_e` from t = 3.5 to 4 and then grows again to that of test 3 at t = 5.

**With a guide field it tears later, into fewer and weaker islands.** One run of test 3
with `Bg = 0.5` (4.4 h on 4 threads). Away from the sheet, B then points 27° out of the
simulation plane and is 1.12 times as strong. The front is as fast as in test 3, so
`M_A` is 6.2 instead of 7, and it squeezes the sheet as much, to a half-width of 2.6
`d_e` (test 3: 2.7). Figure: [`figures/tearing_guide.png`](figures/tearing_guide.png).

| t [1/`Omega_ci`] | reconnected flux [`B0 d_e`]: mean (largest) | in test 3 | islands (mean) | in test 3 | their mean width [`d_e`] | in test 3 |
| --- | --- | --- | --- | --- | --- | --- |
| 2.6-3.9 | 0.30 (0.59) | 1.4 (2.8) | 1.3 | 5.1 | 2.6 | 3.7 |
| 3.9-5.2 | 0.57 (0.66) | 5.8 (6.9) | 3.7 | 5.2 | 3.1 | 5.8 |
| 5.2-6.4 | 0.57 (0.73) | 5.4 (6.0) | 2.3 | 4.4 | 3.4 | 5.5 |

- **Flux.** About five times lower than in test 3 until t = 4 and ten times from then
  on: it stays at 0.4-0.7 `B0 d_e`, while that of test 3 doubles again. This is not
  chance: with the other random seed (to t = 4.2) the flux is 65-100% of that in test 3.
- **Timing.** The front reaches the null at the same time (t = 2.43; test 3: 2.46), but
  the first islands pass 0.3 `B0 d_e` only at t = 3.56 (test 3: 2.65). Before t = 3.5
  the flux cannot be told from the noise of a heated sheet (up to 0.28 `B0 d_e` in the
  isotropic one at rest). It grows fastest at t = 3.7, by 0.003 `B0 c` or 0.03 `v_A B`,
  ten times slower than in test 3.
- **Number of islands.** At most five (t = 3.8-4.0), and one or two from t = 5.8 on
  (test 3: six and four). Each holds only 0.3-0.6 `B0 d_e`, so their number depends on
  the least flux that counts: with 0.2 `B0 d_e` both runs have five at t = 3.9-5.2, with
  0.5 `B0 d_e` this one has one and test 3 still five.
- **The cause is open.** Two things that help test 3 to tear are weaker, and this run
  cannot separate them. The ripples of the front are 0.03-0.08 `n0` rms while it crosses
  the sheet, not 0.16-0.28 (t = 1.9-2.3), and X-points no longer form at their dense
  spots (correlation +0.2, chance ±0.2; in test 3 -0.7). And around the null the ions
  are only 4-5 times hotter across the reversing field than along it (mean of `T_x` and
  `T_z` over `T_y`, t = 2.3-2.8), not 15-19 times.
- **A later crossing may differ.** The ripples do grow, to 0.13-0.22 `n0` at t =
  5.9-6.4, nearly as strong as those of test 3 when its front met the sheet. In the run
  proposed below, where the front reaches the sheet at t = 5.9, a guide field may
  therefore matter less.

These runs have 8 particles per cell and species at the upstream density. From t = 4 on
the flux also varies over the whole length of the box (the 16 `d_i` mode in
`tearing_2d.png`), so the box limits how far the islands can merge. The flux at which
the reconnection settles and the final size of the islands need the larger run below.

### 4. `shock_piston` is unchanged

`shock_csheet` changes no file outside its folder. To be sure, `shock_piston` was built
with and without it and run on one thread, comparing every value of the output at full
precision (9 digits for single, 17 for double precision):

| Run | Compared with | Values | Different |
| --- | --- | --- | --- |
| `shock_piston_window.toml` (1D, to 3.2/`Omega_ci`) | the same run, built without `shock_csheet` | 1.2 million | 0 |
| 2D window run of `shock_piston`, 1200 x 8 cells (`exact/single_tree` in the run folder) | output stored before this pgen existed | 3.0 million | 0 |
| `shock_piston_window.toml` in `shock_csheet`, `csheet_geometry = "none"` | `shock_piston` | 1.2 million | 0 |
| 60 `d_e` window box in which every shift needs the slab fix of `shock_piston`, `"none"` | `shock_piston` with that fix | 14.7 million | 0 |

The first three rows were run before that fix (see [`shock_piston`'s
README](../shock_piston/README.md#details)), which these boxes do not need: with it, the
output of the first two is still the same (the first one compared to 1.5/`Omega_ci`).
As a control on the comparison itself, two runs with different numbers of ranks differ in
428 of 522 variables.

### 5. Other checks

- **Restart in the middle of the crossing** (150 `d_e` box, `x_cs = 60`, checkpoint at
  t = 1.8/`Omega_ci` with the front at the sheet): the particle number stays exact, and
  the front, the null (to 0.04 `d_e`), the piston and the box agree with the
  uninterrupted run until the end at 3.6/`Omega_ci`. The same holds in 2D on 2 ranks
  (100 x 4 `d_e` box, `x_cs = 45`, restart at 1.2/`Omega_ci`): particle number exact,
  front within 0.2 `d_e` and null within 0.02 `d_e` until the end at 2.4/`Omega_ci`.
- **MPI**, the same box on 5 ranks with the sheet centred on a rank edge: exact
  particle number, the front within 0.8 `d_e` and the null within 0.5 `d_e` of the run
  on 1 rank (runs with another number of ranks differ in their noise). In 2D (100 x 8
  `d_e` box, `x_cs = 45`, `ppc0 = 8`, to 2.4/`Omega_ci`, 0.7/`Omega_ci` after the
  crossing), 4 ranks along x: exact particle number, Gauss's law (averaged over y) to
  1e-6 `n_e0` near the piston from the second output on (3e-5 in the first), the front
  within 0.4 `d_e` and the null within 0.2 `d_e` of the run on 1 rank.
- **A sheet that enters through `x_max`** (`x_cs = 160` in a box of 120 `d_e`,
  `ppc0 = 512`; a scratch build without the check that the sheet starts inside the box,
  `bin/csheet_enter.diff` in the run folder) equals the same sheet loaded inside a
  longer box: 12,796 particles per species (derived: 12,800) and, before the shock
  arrives, the same position (to 0.1 `d_e`), width (5.06 and 5.07 `d_e`), `J_z`
  (9.97e-3 and 10.09e-3; derived: 10.00e-3) and temperatures. The shock runs into both
  at the same time. After the crossing the null agrees to 0.3 `d_e` until the end
  (7.6/`Omega_ci`), the front to 0.4 `d_e` until 6.5/`Omega_ci` and to 1.6 `d_e` after
  that, when the small box ends 30-47 `d_e` ahead of it.
- **Other sheets under the shock** (1D, 150 `d_e` box, `x_cs = 60`, `ppc0 = 128`): a
  guide field `Bg = 0.5`, and a thin sheet with fewer particles (`L = 0.5 d_i`,
  `n_cs = 0.5`, hence drifts of 2 `v_A,i`). The shock sweeps up both and goes on for
  the 1.5/`Omega_ci` that these runs follow it. The sheets keep 3201 and 795 particles
  per species (derived: 3200 and 800), Gauss's law holds to 5e-6 `n_e0` near the piston
  from the second output on (4e-4 in the first), and the upstream at `x_max` keeps its
  density and both field components to 0.3% and its temperatures to 2%.
- **Automated reviews** of the code, the physics and the analysis (separate agents,
  each finding checked by another one) re-derived the equilibrium and tested the
  sampler, the window over 118 shifts in 1D, 2D and 3D, and about 30 wrong or unusual
  inputs. The `tearing` command was tested on made-up fields with known islands. What
  they found is fixed or listed under [Open points](#open-points).

## A LUMI-sized run

Same physics as test 3, larger in every respect that limits it. In
`shock_csheet_2d_window.toml`:

| Key | Test 3 (laptop) | LUMI | Why |
| --- | --- | --- | --- |
| `resolution`, `extent` | 700 x 400 cells, 28 x 16 `d_i` | 2400 x 1000 cells, 96 x 40 `d_i` | 8-13 islands (see below) instead of six, so that they can merge more than once; along x the box of the reference run |
| `x_cs` | 75 (15 `d_i`) | 200 (40 `d_i`) | a fully formed shock, and room for islands on both sides: in the reference run the plasma that starts at 40 `d_i` ends up 13-14 `d_i` ahead of the piston (the sheet of test 2: 15.6 `d_i`) |
| `Bphi` | 90 | -90 | the field at the piston is then that of the reference run, which is the control |
| `ppc0` | 16 | 64 | half the particle noise; as the reference run |
| `runtime` | 1625 (6.5/`Omega_ci`) | 5000 (20/`Omega_ci`) | 14/`Omega_ci` after the crossing instead of 4: the islands were still merging |
| `maxnpart` | 6e6 | 8e7 on 8 ranks, 4e7 on 16 | per species and rank; the reference run has 4e7 on 8 ranks for half the cells |
| `[output.particles]`, `[output.spectra]` | off | those of the reference run, with `interval_time = 125.0` (0.5/`Omega_ci`) in both | ion phase space, spectra |
| `[checkpoint]` | off (the run above wrote two, at t = 3.2 and 6.4) | `interval_time = 1000.0`, `keep = 2` | to continue a job that runs out of time |

The input is ready: `lumi/facing_2d_lumi.toml` in the run folder. With `ppc0 = 2` it
has passed a start test on the laptop (8 ranks, 400 steps, first output of every kind).
Stopped and continued from a checkpoint, it gives the same plasma up to the last 23
`d_e` before `x_max`, where the refresh band draws new random momenta. This pgen has
not been built for or run on a GPU yet, so start with a short test there.

**Islands to expect.** The shock is older when it reaches this sheet (t =
5.9/`Omega_ci`). In the reference run the ripples of its front are stronger by then
(0.28-0.33 `n0` rms, 0.12 at t = 2) and 3-5 `d_i` long. If they set the places of the
islands as in test 3, 8-13 fit in `L_y = 40 d_i`. The places may be less clear, since
these ripples change while the front crosses the sheet: 0.5/`Omega_ci` apart they
correlate at 0.2-0.4 along y (0.2 is chance), in test 3 at 0.8-0.9 (0.7 with the other
seed) until the front is at the null. The ions lose their anisotropy sooner: in the
plasma that starts at 40 `d_i` the ratio of `T_i` across B to `T_i` along B is 13 when
the front passes, 6 after 0.6/`Omega_ci` and below 4 after 1.1/`Omega_ci`. At the null
of test 3 it falls to 4 only after 1.7/`Omega_ci`. This should not prevent the islands:
in test 3 they formed with `T_y` = `T_z` as well, and at 3-5 `d_i` `k w` is 0.65-1.1
instead of 1.5, about where even an isotropic sheet can tear, if slowly (the one at
rest in test 3 did not get beyond its noise in 4/`Omega_ci`). Their spacing will
therefore not rule out ordinary tearing, as it does in test 3; only their places,
compared with the ripples, can show that the front starts them.

**Cost**, scaled from `../shock_piston/phaseC_s3_c5_window_bphi90.toml` (96 x 20
`d_i`, `ppc0 = 64`, 20/`Omega_ci`: 1 h 14 min on one LUMI-G node). Its log fits

    time per step = 9.8 ms + 1.81 ns x particles on the busiest rank    (rms 2.7 ms)

over its 78,567 steps, without the 26 slowest. The busiest rank holds 9.6e6 particles
(both species) at the start and 3.0e7 at the end. With twice the cells along y, and
the particles per rank taken from the density in that run:

| Layout | Time per step (mean) | Wall time | Cost |
| --- | --- | --- | --- |
| 1 node, 8 ranks of 300 columns | 103 ms | 2.3 h | 2.3 node-hours |
| 2 nodes, 16 ranks of 150 columns | 62 ms | 1.35 h | 2.7 node-hours |

If the constant part grows with the number of rows, add up to 10 ms per step. Ask for 3
h of job time on one node, or 2 h on two. The fields, written every 0.1/`Omega_ci`,
take 49 GB, every 50th particle 4 GB, and each checkpoint 9-15 GB (two are kept).
entity's load balancing (`simulation.domain.load_balance`, off by default) could save
up to 40%, since the busiest rank holds 1.8 times the average over the run, but it has
not been tested with the moving window.

The reference run is the control without a sheet. A cheaper first step is the same run
at `L_y = 20 d_i`, 500 cells, at the cost of the reference (1 h 14 min on one node); it
holds 4-6 islands at the start and compares one to one with the control.

## Open points

- **Keep `[setup]`, `[scales]`, `ppc0`, the resolution, the extent and the mass and
  charge of the species the same in all inputs of a chain of restarts.** entity
  restarts with the values stored in the checkpoint, not those of the new input file,
  but stores the latter in the next checkpoint. A changed `x_cs`, `Bphi` or `larmor0`
  is thus ignored in the first restart and used in the second, without a message. The
  runtime, output, `maxnpart`, boundaries and `[algorithms]` are taken from the new
  input at once.
- **Temperatures from `output.stats`.** entity computes the `T^ij` of a species with
  mass `m` as `u_i u_j / (m gamma)` instead of `m u_i u_j / gamma`
  (`src/kernels/reduced_stats.hpp`), so the ion pressures there are `m^2` = 625
  times too small. The field output is right, and the scripts here use that.
- **The `MATCH` layer of a moving window leaves `div B` in the plasma (2D/3D)**, in
  `shock_piston` too. It damps `B_x` and `B_y` each at its own nodes, with a weight
  that changes along x, and what it leaves stays on the grid when the window moves on.
  In test 3 `div B` is 4.8e-3 `B0/d_e` rms in the cell-centred output (2.4e-3 in the
  LUMI reference run), against 1-3e-5 from round-off in plasma that was never in the
  layer. The field that goes with it is 0.1-0.4% of `B0`, at most a quarter of the
  thermal fluctuations, so the plasma hardly notices. But do not integrate B over long
  paths through that plasma: `shock_csheet.py` takes the variation of the flux function
  along y from `B_x` at the null. Damping only the y-mean of `B_y`, and not `B_x`,
  would avoid it; the absorption of waves would then need a new test.
- **`shock_piston.py` swaps x and y for square 2D grids** (`nx = ny`) from CPU runs: it
  tells the axes apart by the shape of the arrays. `shock_csheet.py` takes the order
  from the file.
- **Physics left open:** what the ion streams along x contribute to the tearing, how
  much of its later growth is due to the anisotropy, and why a guide field weakens it so
  much (test 3); why `T_e` at the centre rises with a guide field (test 1).
- **Not tested:** GPU builds, load balancing, and 3D runs (only the window shift was
  tested in 3D).

## Geometry 2: a sheet along x (design note)

Not implemented. The sheet normal is along y, and two sheets keep y periodic:

    B_x(y) = B [tanh((y - y1) / L) - tanh((y - y2) / L) - 1],    B_z = Bg

The shock then runs *along* B, quasi-parallel on both sides of each sheet. That
is different physics from geometry 1: slow shock formation, reflected ions that
stream far upstream, and a foreshock with its own waves.

**In the profile** (`struct Upstream`, one new `CSheet` value, 2D/3D only):

- `bx1` as above, `bx2 = 0`, `bx3 = Bg`;
- `harris_density` = `sech^2((y - y1) / L) + sech^2((y - y2) / L)`;
- `current_sign`: `J_z = -dB_x/dy`, so -1 near `y1` and +1 near `y2`.

Temperatures and drifts are those of the facing sheet. The initial state, the slab, the
`MATCH` target and the refresh band take the full position, so the loader and the
boundary values follow without further code. The input checks need a counterpart to
`CheckFacingSheet`: `Btheta = 0`, y periodic, and `y1`, `y2` and their periodic images
at least ~`10 L` apart. A single sheet (`tanh` only) would need conducting walls in y.

**What changes at the boundaries:**

- **`MATCH` layer.** Its target depends on y (evaluated at every node, so this
  works) and now includes the field normal to the boundary. The damping of the
  mean of `E_y` stays right, since that mean still never enters `div E`; it is
  x-only and averages over y, so every rank must keep the whole y extent
  (`decomposition = [-1, 1]`, as now). But it absorbs less: `E_y` of a wave that is
  symmetric about the sheets has opposite signs on their two sides, so no mean.
  Waves running along B also reach the layer head-on, with both polarisations. Its
  absorption should be tested again.
- **Slab injection.** The sheets cross `x_max` all the time: every slab carries
  its part of both Harris populations. In geometry 1 their density in the slab
  is practically zero, so this path is only covered by a separate test.
- **Refresh band.** Field lines cross it. Electrons stream into it, and so
  do ions reflected at the shock. The band turns those ions into plasma at rest,
  which comes on top of the plasma of the slabs and reaches the shock later. Either
  the box is long enough that no reflected ion arrives, or the next slab has to get
  one electron-ion pair less for every ion the band stops, counted per row in y.
  `shock_piston` does this with `setup.compensate_stopped_ions`; this pgen has its
  own copy of the band and the slab, where it would have to be added. Do not let
  the band spare these ions, and do not turn it off: `REFLECT` would then send them
  back to the shock, which reflects them again. In a 1D test of `shock_piston`
  (`theta_Bn = 15`, 64 `d_i` window), turning it off made 208 ions above 20 times the
  energy of an ion at the piston speed by 26/`Omega_ci`, where a long box has none.
- **Particles at `x_max`.** `REFLECT` keeps the Maxwellian intact but would
  send reflected ions back, if the band did not stop them; in geometry 1 the field
  holds them near the shock.
- **`CONDUCTOR` at `x_min`** sets `B_x` to zero on the wall and mirrors it with
  the opposite sign in the ghost cells. Plasma within two cells of `x_min` would
  feel that, so the window lag has to stay on. Behind the piston there is no
  plasma to carry the sheet's current, so a long empty gap (fixed box) will not
  hold this field; use the moving window.

**Tried in a scratch copy** (24 more lines, without input checks; the changes are in
`~/entity_output/shock_csheet/bin/csheet_along.diff`): the double sheet loads with the
derived current, density and pressure and holds for the 0.5/`Omega_ci` of the test.
With the piston and the moving window, the plasma and the field that come in through
`x_max` have them as well (`J_z` = -20.4 and 20.3 ± 0.6e-3 at the two sheets of
`L = 0.5 d_i`, derived: ∓20e-3). The shock itself was not followed.

A useful run needs a longer upstream and more time (30-50/`Omega_ci`) than geometry
1, on top of `L_y` for two sheets. In 1D runs of `shock_piston` without a sheet
(`theta_Bn` = 15 to 45, not 0 as here; `ppc0 = 64`) the first reflected ions need
110-120 `d_i` of box ahead of the shock at 30/`Omega_ci`, and another 2-4 `d_i` per
1/`Omega_ci` (the whole box 4-6, since the downstream grows too). In 2D they should
get further: plan a box of 200 `d_i` for 30/`Omega_ci`. See
[Oblique shocks](../shock_piston/README.md#oblique-and-quasi-parallel-shocks) there.
