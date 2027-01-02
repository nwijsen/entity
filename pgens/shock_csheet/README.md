# `shock_csheet`: piston-driven shock into current sheets

A reflecting piston drives a shock into an electron-ion plasma at rest, as in
[`shock_piston`](../shock_piston/README.md), but the upstream holds current sheets, which
the shock runs into and sweeps up: one that faces the shock, or a pair at any angle to it
([Tilted sheets](#tilted-sheets)).

In short, for the facing sheet ([tests](#tests)): without the piston it stays in
equilibrium for the 12/`Omega_ci` tested. In 1D a shock of `M_A` = 7 crosses it, squeezes
it to half its width and goes on at the same speed; nothing reconnects. In 2D, with B in
the plane, five magnetic islands appear 0.3/`Omega_ci` after the front has reached the
null, at places set by the density ripples behind the front. With a guide field of 0.5
`B0` the sheet tears later, and five to ten times less flux reconnects. `shock_piston`
itself is not touched: its output is the same, bit for bit. [Proposed
next](#a-lumi-sized-run): 96 x 40 `d_i`, `ppc0 = 64`, 20/`Omega_ci`, 2.3 h on one LUMI-G
node.

Tilted sheets ([tests](#tests-of-the-tilted-sheets)): a pair at 30 to 90 deg loads as
derived, sheets along x hold for the 30/`Omega_ci` tested, and what comes in at `x_max` is
as good as what was loaded. A shock that meets sheets at 45 deg makes both tear about
0.5/`Omega_ci` after it has passed. Field and current can be turned [out of the
plane](#field-and-current-turned-about-the-normal-clock), up to sheets that carry their
current in the plane and cannot tear there; that needs a [region at
`x_max`](#the-reload-region) that is loaded anew at every shift of the window. Such sheets
kink instead: those of 1 `d_i` slowly enough for the long runs, those of 0.5 `d_i` not.
[Ready](#runs-for-lumi-and-hortense-tilted-sheets): shocks into sheets at 30, 60 and 75
deg, at 60 deg also with `clock = 90`, and without sheets for comparison with that one. Of
all these runs only the sheets at rest have finished so far. With [load
balancing](#load-balancing-and-sorting) a shock into sheets takes 4-5 h on one LUMI-G node
or 35-45 h on one node of Hortense, instead of 9-10 h or 85-100 h.

The piston, the moving window, the `MATCH` layer, the refresh band, the compensation of
stopped ions and the restart guard are those of `shock_piston`; its README describes them
and the tests behind them. The difference is that the upstream is a function of position
(`struct Upstream` in `pgen.hpp`), selected with `setup.csheet_geometry`:

| `csheet_geometry` | Upstream |
| --- | --- |
| `"facing"` (default) | sheet plane normal along x, so the sheet faces the shock |
| `"tilted"` | a pair of sheets of opposite polarity, their normal at the angle `tilt` to x (2D) |
| `"none"` | no sheet: the uniform upstream of `shock_piston`, for control runs |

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
| [reload region](#the-reload-region), instead of the slab and the band | `E_y = E_z = 0`, `B_z` the profile, `E_x` from the charge | all taken out; background + Harris population of the region |

The facing sheet has to start inside the initial box, at least `5 L` from `x_min` and from
`x_max` or the `MATCH` layer there (checked). In normal runs the slab, the `MATCH`
target and the refresh band therefore see the far side of the sheet, `+B` (`-B` for
`Bphi = -90`) and a vanishing Harris density, but they use the profile everywhere
(tested with a sheet that enters through `x_max`). Tilted sheets cross `x_max` all the
time, and every slab brings its part of them.

As in `shock_piston`, the field reset of a new slab starts half a cell inside it, so that
round-off cannot add a column that already holds plasma. On one thread `"none"` gives
the results of `shock_piston` bit for bit.

The boundaries of the shock runs are those of `shock_piston`. At `x_min`, behind the
piston: `CONDUCTOR` for the fields and `REFLECT` for the particles. At `x_max`:
`MATCH` (`ds = 20 d_e`) and `REFLECT`. y is periodic.

## Inputs

All keys of `shock_piston` but those that cut the downstream (`downstream_length` and its
companions), plus:

| `[setup]` key | Default | Meaning |
| --- | --- | --- |
| `csheet_geometry` | `"facing"` | `"facing"`, `"tilted"` or `"none"` |
| `x_cs` | required; `"tilted"`: 0 | centre of the facing sheet [code units, lab frame]; moves tilted sheets along x |
| `tilt` | required for `"tilted"` | angle between the normal of the sheets and x [deg], above 0 and up to 90 (sheets along x) |
| `L` | 1 `d_i` | half-thickness; `d_i = skindepth0 sqrt(2 m_i / m_e)`, of the background |
| `n_cs` | `1.0` | peak density of the Harris population [`n0`, both species] |
| `Bg` | `0.0` | uniform guide field along z (with `clock`: along the current) [`B0`]; also added to the field of `"none"` |
| `clock` | `0.0` | `"tilted"`: [field and current turned about the normal of the sheets](#field-and-current-turned-about-the-normal-clock) [deg], 0 to 90 (current in the plane, `B_z` reverses) |
| `reload_width` | `0.0` (off) | [region at `x_max`](#the-reload-region) whose plasma is replaced at every shift of the window [`d_e`]; needed for `clock` > 0, unless x is periodic |

For the facing sheet `Btheta` must be 90 and `Bphi` 90 or -90, and x cannot be
periodic: a single sheet reverses the field. For tilted sheets leave both keys out: `tilt`
fixes the direction of `B` (see [what else is checked](#tilted-sheets)). As everywhere in
entity's input, write real numbers with a decimal point (`5.0`, not `5`).

With sheets, every slab brings a random number of Harris pairs. The lines "Harris pairs" in
`<name>.info` add them up (since the start, or since the last restart, which begins a new
file), next to the lines "stopped ions" of `compensate_stopped_ions`; with a reload region
the lines "reload region" count all that is taken out and loaded there. With them the
particle number can be checked exactly: `shock_csheet.py shock` does it for tilted sheets
and for runs without sheets. Without a reload region a long 2D run comes out a few pairs
short, `tilt60` about 5000 of 3.4e8: entity's injector works out the number of pairs in
every new slab in single precision, and far along x that leaves out about 5 of 110,592.
(The same arithmetic in a script gives the 675 pairs that `phaseC_s3_c5_window` was short
of on LUMI.) `shock` says how many are due to that.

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
| `csheet_equilibrium_tilt90.toml`, `csheet_equilibrium_tilt90_L10.toml`, `shock_csheet_tilt60.toml`, `shock_csheet_tilt60_bg05.toml`, `shock_csheet_tilt60_clock90.toml`, `shock_csheet_none_th90.toml`, `shock_csheet_tilt30.toml`, `shock_csheet_tilt75.toml`, `gpu_test_tilted.toml` | [tilted sheets](#runs-for-lumi-and-hortense-tilted-sheets), for LUMI and Hortense |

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
python $S crossing    RUN/shock_csheet_tilt60    [--control ...]  # around the points where tilted sheets meet the front
```

`--control` takes the output folder of the same run without the sheet (`equilibrium`,
`shock`, `crossing`) or of the same sheet without the shock (`tearing`). Each command prints its
tables and writes them, with a figure, next to the output folder (or in `--out`);
`shock` adds the ion phase space (`phase.png`) if the run wrote particles. The reduced
data of the run always stay next to the output, in `profiles.pkl`, `ridge.pkl`, `front.pkl`
and `crossing.pkl` (up to 77 MB here), and are used again until the output changes. The commands of
`shock_piston.py` work on these runs as well (`snap` and `xt`, and `phase` where the
input writes particles, as that of test 2 does). Its `shock` knows nothing of the
sheet, though: it fits a single speed (by default to the second half of the run), puts
the front 5-10 `d_e` too far ahead while it crosses the sheet, and can take a sheet
with `n_cs > 1` for the shock.

On tilted sheets the commands work as follows:

- `equilibrium` averages along the sheets: the profiles are those along the normal, in the
  axes of each sheet, over both of them, which doubles the number of particles.
- `shock` finds the front in every row of cells along x, against the density loaded there.
  It gives its speed and how uneven it is, averages over the plasma behind it, the sheets
  ahead of it (as loaded, and as they came in at `x_max`) and the particle number. Runs
  without sheets, those of `shock_piston` included, get the same report, but for the
  sheets.
- `tearing` follows each sheet along its own null line, by where its plasma was loaded, and
  gives the reconnected flux and the islands ahead of the front and behind it, and by the
  time since the front passed. There is no `--control` here: the sheets ahead of the front
  are the control.
- `crossing` is for tilted sheets only: it averages around the points where they meet the
  front ([there](#where-the-sheets-meet-the-front-crossing)).
- With [`clock`](#field-and-current-turned-about-the-normal-clock) the axes of a sheet turn
  with its field, and `shock` and `crossing` give the two sheets of a pair separately. At
  `clock = 90` no field reverses in the plane, so there are no islands: `tearing` then
  follows the null of `B_z` and gives the flux of `B_z` that the sheets have lost.

`../shock_piston/acceleration.py` (energetic ions) takes these runs too, if they wrote
ions. It then finds the front as above and leaves out which ions waves have turned back:
that test assumes a uniform upstream field.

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
(its README.md lists them). The output of the runs of sections 4 and 5 (except the "other
sheets"), of the start tests of the LUMI input and of the double sheet along x was
deleted on 28 December 2026: only their inputs, small logs, tables and figures are left.
Most runs used earlier builds of this pgen, which give the same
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

`shock_csheet` changes no C++ file outside its folder. To be sure, `shock_piston` was
built with and without it and run on one thread, comparing every value of the output at
full precision (9 digits for single, 17 for double precision):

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
entity's [load balancing](#load-balancing-and-sorting) could save up to 40%, since the
busiest rank holds 1.8 times the average over the run.

The reference run is the control without a sheet. A cheaper first step is the same run
at `L_y = 20 d_i`, 500 cells, at the cost of the reference (1 h 14 min on one node); it
holds 4-6 islands at the start and compares one to one with the control.

## Load balancing and sorting

The ranks that hold the shocked plasma have most of the particles, and all others wait for
them: in `tilt60` on 32 ranks the fullest would hold 2.8 times the average, over the whole
run. entity can move the borders between the ranks during a run, and it can sort the
particles by cell, which makes the steps faster:

```toml
  [simulation.domain.load_balance]
    enable   = true
    interval = 50                 # steps

[particles]
  spatial_sorting_interval = 50   # steps (0, the default: never)
```

Both are on in `shock_csheet_tilt30.toml`, `tilt60`, `tilt60_bg05`, `tilt60_clock90`,
`tilt75` and `none_th90`, and off in all other inputs. They work together with the moving
window, the refresh band, the compensation of stopped ions, the [reload
region](#the-reload-region), `setup.seed`, ions followed by number, and restarts.

- **What it does.** Every `interval` steps each border between two ranks moves by up to 3
  cells towards the rank with more particles, unless the fullest and the emptiest differ
  by less than 10% of the average (`tolerance`). The front moves half a cell along the
  window in 50 steps, so that is fast enough. No border moves into a rank that is down to
  10 cells: with very many ranks the fullest stays above the average.
- **Restarts.** Balancing can be switched on or off in the input of a restart. The sorting
  interval is read from the checkpoint, like `[setup]`: a new value counts from the second
  restart on ([why](#open-points)).
- **Random numbers.** entity builds new subdomains when it reads a checkpoint with borders
  that have moved, with its own seeds. With `setup.seed` the generator therefore seeds
  them again in the first step of every restart.
- **`maxnpart`** can be smaller, since the particles are shared out evenly:
  [below](#runs-for-lumi-and-hortense-tilted-sheets).

**Two corrections in `src/`** go with it, 13 lines in all. They are in this branch, since
commit 64bd22f0, but not in the `src/` on Hortense, which is that of 9dff66ae: use 32
ranks in all there. With them, `E`, `B` and the densities stay the same, bit for bit, in a
run that both versions can do. Without them:

- A run stops with "dx2 must be equal to dx1 in 2D" when a rank is narrow and far along x.
  entity takes the cell size of each rank from its edges, in single precision, and allows
  for less rounding than that brings. In a model of the balancing, with 40 density
  profiles that differ in front speed, compression and width, `tilt60` and `tilt75` always
  get through with up to 64 ranks, and `tilt30` with 32. With 40 ranks one of 40 `tilt30`
  runs stops, with 48 nine in ten, at 17/`Omega_ci` or later. With 96 ranks every run
  stops, `tilt60` typically at 3/`Omega_ci`. With `B` out of the plane the front is faster
  (the model takes 1.3 to 1.8 `v_p`). On 32 ranks `tilt60_clock90` and `none_th90` get
  through with all of 360 profiles, on 64 eight of 40 and 22 of 30 stop, and with 48 ranks
  `none_th90` already does in one case of six. With the corrections none does, up to 128.
- `J` is 0 in an output that is written in a step with balancing. Here these never meet:
  outputs follow steps 1, 1965, 3929, ... and balancings multiples of 50.

**Tests**, on CPUs, with the corrections unless noted. Tests 4 and 5 [of the tilted
sheets](#tests-of-the-tilted-sheets) again. Fullest rank: its particles over the average
of all ranks, at the end and at most.

| run | ranks | balanced every | sorted every | fullest rank | front [`v_p`] | pairs left out | particle number off by |
| --- | --- | --- | --- | --- | --- | --- | --- |
| test 4 | 4 | – | – | 1.60; 1.61 | 1.29 ± 0.02 | – | 0 in 30 outputs |
|  | 4 | 50 | – | 1.03; 1.06 | 1.29 ± 0.02 | – | 0 in 30 outputs |
|  | 8 | 20 | 50 | 1.04; 1.09 | 1.29 ± 0.02 | – | 0 in 30 outputs |
|  | 4 | – | 50 | 1.61; 1.62 | 1.29 ± 0.02 | – | 0 in 30 outputs |
| test 4, box 4 times as long, `ppc0 = 8` | 32 | 50 | 50 | 1.26; 1.29 | 1.28 ± 0.02 | – | 0 in 30 outputs |
|  | 64 | 50 | 50 | 1.52; 1.56 | 1.29 ± 0.02 | – | 0 in 30 outputs |
| test 5 | 4 | – | – | 1.75; 1.82 | 1.18 ± 0.09 | 239,384 | 0 in 40 outputs |
|  | 4 | 50 | – | 1.05; 1.06 | 1.19 ± 0.10 | 238,284 | 0 in 40 outputs |
|  | 4 | 20 | 50 | 1.04; 1.06 | 1.18 ± 0.09 | 238,537 | 0 in 40 outputs |
|  | 8 | 20 | – | 1.09; 1.12 | 1.18 ± 0.10 | 240,707 | 0 in 40 outputs |
| test 5 from 2/`Omega_ci` on | 4 | – | – | 1.75; 1.82 | 0.93 ± 0.03 | 205,131 | 0 in 20 outputs |
|  | 4 | 50, also before | – | 1.05; 1.06 | 0.93 ± 0.03 | 204,120 | 0 in 20 outputs |
|  | 4 | 50, not before | – | 1.03; 1.12 | 0.93 ± 0.03 | 205,383 | 0 in 20 outputs |

- **32 and 64 ranks**, in test 4 with 1440 columns instead of 360, so that each has 45 or
  22 at the start. The ranks behind the front narrow down to 21 and 12 columns. Without
  balancing the fullest would hold 3 to 4 times the average. The model that the [run
  times](#runs-for-lumi-and-hortense-tilted-sheets) come from gives at most 1.37 for 32
  ranks and 1.58 to 1.82 for 64. Sheets that came in: 2.55 `d_e`, `n_i` 1.94 `n0`, `J_z`
  18.6e-3 with 32 ranks, 2.57 `d_e`, 1.92 `n0` and 18.3e-3 with 64. The run on 32 ranks
  did without the corrections.
- **Sheets that come in at `x_max`** in test 4: half-width 2.53-2.55 `d_e`, `n_i` 1.98
  `n0`, `J_z` 19.3-19.6e-3 `q0 n0 c` (2.55, 1.97 and 19.3e-3 without balancing). Density,
  `B` and temperatures behind the front and `div B` are as without it, too.
- **Gauss's law.** In the output the residual changes by up to 4e-5 `n_e0` instead of
  5e-6. That is the check, not the run: it takes one cell size everywhere, while every
  rank has its own, rounded one, the more so the narrower it is.
- **Particle number.** On 8 ranks test 5 starts with 2 pairs fewer than it should have,
  and keeps them fewer: every rank rounds the number of background pairs that it loads.
  `shock` says so. Nothing is lost during the run. (The injector of entity can round a
  position up to `x_max`, and balancing in the same step would lose that pair. This pgen
  therefore puts it into the last cell. Runs with its version of 1 January 2027 can end up
  a few pairs short, about 10 of 4e8 in the long ones: an electron and an ion at the same
  place, so no charge.)
- **Restarts.** From the checkpoint of a balanced run at 2/`Omega_ci` everything goes on
  as it does without one. Switching balancing on in the restart of a run that began
  without it works as well: 300 steps later the fullest rank is at 1.12 times the average
  (1.48 without).
- **`setup.seed`**: two restarts from a balanced checkpoint with the same seed give the
  same output, bit for bit; with other seeds it differs. (The y positions of the cells
  differ in the last digit, 1e-5 `d_e`: each rank writes them from its own edges.)
- **Ions followed by number**: no number occurs twice in an output, none is lost, and no
  ion moves faster than 0.25 c between two outputs. `acceleration.py` gives the same
  picture as without balancing: 490,000 ions meet the front (485,000), 3546 and 3162 leave
  it upstream again (2919), the most energetic has 6.1 and 6.3 `E_p` (6.2).
- **Spectra** per bin of x hold every particle, in its bin (to 8 of 65,000, from
  rounding).
- **`facing` and `none`** in 2D, balanced every 20 steps and sorted every 50: on 4 ranks
  the front stays within 0.33 `d_e` of that without balancing in all 16 outputs, on 8
  within 0.67 (a cell is 0.33), and the particle number is exact. Fullest rank at most
  1.09 times the average on 4 ranks (1.88 without), 1.17 on 8.
- **Switched off**, the output of this pgen is the same as before, bit for bit, on one
  thread: nine runs of `facing`, `none` and `tilted`, two of them restarts, 300 million
  values.
- **Two threads per rank**, and ranks of 19 cells at `x` = 950 `d_e`, where the code
  without the corrections stops: no errors.

**Time per step**, on 4 threads of a laptop: sorting takes 9% off in a box like one rank
of `tilt60` behind the shock (80 x 1152 cells, 2.9 million particles: 125 ms per step
without, 114 to 115 ms when sorted every 20, 50 or 200 steps), and 2-5% in test 4 (93 ms;
88 to 94 ms). The interval hardly matters; 50 is that of the balancing. Long runs may gain
more: the first box starts in order, and without sorting the order goes on decaying. One
balancing takes about a twentieth of the time of a step, so every 50 steps it costs next
to nothing. What it saves, the wait for the fullest rank, is in the [run
times](#runs-for-lumi-and-hortense-tilted-sheets) of the long runs.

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
  thermal fluctuations, so the plasma hardly notices. (With tilted sheets it can be more,
  see [there](#what-the-boundaries-do-to-tilted-sheets).) But do not integrate B over long
  paths through that plasma: `shock_csheet.py` takes the flux function from
  `laplacian(A_z) = -J_z`, the curl of B. Damping only the y-mean of `B_y`, and not `B_x`,
  would avoid it; the absorption of waves would then need a new test.
- **`shock_piston.py` swaps x and y for square 2D grids** (`nx = ny`) from CPU runs: it
  tells the axes apart by the shape of the arrays. `shock_csheet.py` takes the order
  from the file.
- **Physics left open:** what the ion streams along x contribute to the tearing, how
  much of its later growth is due to the anisotropy, and why a guide field weakens it so
  much (test 3); why `T_e` at the centre rises with a guide field (test 1).
- **Not tested:** GPU builds, and 3D runs (only the window shift was tested in 3D). For
  tilted sheets see [their tests](#tests-of-the-tilted-sheets).

## Tilted sheets

`csheet_geometry = "tilted"` puts a pair of Harris sheets into the upstream whose normal
is at the angle `tilt` to the shock normal, with the reversing field in the simulation
plane (2D). y is periodic, and the height `L_y` of the box holds one pair of opposite
polarity. With `c = cos(tilt)` and `s = sin(tilt)`:

    S = (x - x_cs) c + y s,    D = L_y s / 2,    m = floor(S / D),    u = S - (m + 1/2) D
    B_x = -s p Bmag F(u, s dy/2),    B_y = c p Bmag F(u, c dx/2),    B_z = Bg,    E = 0
    n   = n0 + n_cs sech^2(u / L)
    F(u, d) = (L / 2d) ln[(1 + q) / (1 - q)],    q = tanh(u / L) tanh(d / L)

- `D` is the distance between two sheets along their normal, `u` the distance from the
  nearest one, and `p` its polarity: +1 for even `m`, -1 for odd. `J_z` and the drifts
  have the sign of `p`; temperatures and drift speeds are [those of the facing
  sheet](#equilibrium-in-code-units).
- `F` is `tanh(u / L)`, averaged over the face of the cell on which the component sits.
  `B` is then the curl of `A_z = -p Bmag L ln cosh(u / L)` at the corners of the cells,
  so that `div B = 0` holds on the grid. (The code uses the same thing in the form
  `(L / d) atanh(q)`.)
- Beyond the sheets `B` is at `theta_Bn` to the shock normal:
  `cos(theta_Bn) = s Bmag / sqrt(Bmag^2 + Bg^2)`, or `theta_Bn = 90 - tilt` without a
  guide field. `tilt = 90` is a pair of sheets along x, with the shock running along
  `B`.
- The box holds two continuous sheets, one of each polarity: for `tilt < 90` a sheet
  that leaves it at the top goes on at the bottom. Along x a sheet follows every
  `D / c`.
- `x_cs` (default 0) only moves the pair along x.

The run stops with a message unless

- it is 2D (or 3D, which is untested) with a periodic y, and `0 < tilt <= 90`;
- the sheets are at least `10 L` apart (`D >= 10 L`);
- `Btheta` and `Bphi` are left out, since `tilt` fixes them;
- x is not periodic, or the sheets fit: `L_x c` is a multiple of `2 D`. If not, the
  message gives the closest `tilt` that does.

`<name>.info` has `D` and `theta_Bn`.

### Field and current turned about the normal: `clock`

`setup.clock` (0 to 90 deg, default 0) turns the field that reverses and the current of
tilted sheets about their normal, out of the plane of the simulation. With
`t = (-s, c, 0)`, the direction along the sheets in the plane, `z = (0, 0, 1)` and
`e = cos(clock) z - sin(clock) t`:

    B = p Bmag tanh(u / L) [cos(clock) t + sin(clock) z] + Bg e
    J and the drifts along p e

- Density, temperatures, drift speeds and the pressure balance stay as they are. The part
  of `B` in the plane is averaged over the faces as above; `B_z` does not enter `div B`.
- **`clock = 90`**: `B_z` reverses, and the current runs along the sheets, in the plane.
  Such sheets cannot tear here, since their islands would need a wave vector along z. They
  show what sheets do to a shock without reconnection. What grows in the plane instead is
  a kink of the sheets, at `L = 1 d_i` slowly ([test 8](#tests-of-the-tilted-sheets)).
- **The shock changes too**: `cos(theta_Bn) = sin(tilt) cos(clock)` without a guide field.
  At `clock = 90` it is the perpendicular one, `theta_Bn = 90`, at any `tilt`.
- **Ions run ahead of it all the same**: the field in which they gyrate reverses at every
  sheet, so they get on from one to the next, or along one. In [test
  9](#tests-of-the-tilted-sheets) at `tilt = 60`, `clock = 90` there are 13 times as many
  ions from the shock ahead of the front after 2.8/`Omega_ci` as without sheets. 1% of
  them are more than 53 `d_e` ahead (without sheets: 7.5), and the farthest run at 0.23 c,
  the front at 0.12 c. There the sheets are 5.5 `d_i` apart. In the field of
  `shock_csheet_tilt60_clock90.toml` they are 20 `d_i` apart. Test particles there
  (`~/entity_output/clock/work/orbits_long.py`), with the front at 0.1435 c = 1.59 `v_p`
  as in the LUMI run without sheets `phaseC_s3_c5_window`: 5 to 15% of the ions that leave
  the front outrun it for good, and after 30/`Omega_ci` 99.9% of those ahead are within 70
  to 83 `d_i`.
- The guide field runs along the current. For `clock > 0` it has a part in the plane that
  is the same on both sides of a sheet, so `theta_Bn` is not. `<name>.info` has both
  angles.
- The two sheets of a pair are mirror images of each other only for `clock = 0`. At
  `clock = 90` the electrons of the current drift towards the shock in the sheets with
  `p = +1` and away from it in those with `p = -1`.
- Part of the current runs along x and through `x_max`. The run therefore stops with a
  message without the region below, unless x is periodic.

### The reload region

`setup.reload_width` [`d_e`] (default 0: off; 2D, with the moving window and `MATCH`). At
every shift of the window all plasma in the last `reload_width` at `x_max` is taken out,
and the undisturbed upstream is loaded there, not only in the new slab. The wall at
`x_max` reflects particles, and so stops a current along x: what that does to the plasma
stays in this region.

- **Width.** It has to be wider than light goes between two shifts, `3 dx / v_p`: 6.7
  `d_e` with 5 cells per `d_e` and `v_p = 0.09 c`. `shock_csheet_tilt60_clock90.toml`
  takes 1.2 times that, `reload_width = 8.0`. `<name>.info` has both numbers, and a
  warning if the region is narrower.
- **It replaces** the refresh band and `compensate_stopped_ions`: ions from the shock that
  get there are taken out with the rest. The run stops with a message if they are
  combined.
- **Fields.** In the region `E_y` and `E_z` are set to 0 and `B_z` to the profile; `B_x`
  and `B_y` are left to the `MATCH` layer. `E_x` goes on from its value just ahead of the
  region, with the charge that the cut has left, so that `div E = rho` holds. This field
  would go on to `x_max` and ring there, so the new electrons are moved along x, by some
  hundredths of a cell, such that `E_x` ends at the edge of the region, within the width
  of a particle. Taken to 0 over 2, 4, 8 or 12 cells instead of one, it leaves more noise
  ahead of the region, the more the longer.
- **Ranks.** The region can lie on several ranks, and the ranks can be balanced.
- **Particle number.** The lines "reload region" in `<name>.info` give the electrons and
  ions taken out and the pairs loaded at every shift. `shock` counts with them;
  `downstream_cut.py check` does not know them.
- **Ions followed by number.** Each rank has 4.3e9 numbers. If the last one gave one to
  every ion it ever loads, `tilt30` would take 3.2e9 of them in 30/`Omega_ci`, and a
  longer or larger run too many. So the region only lends its numbers: an ion gets one of
  its own at the first shift after it has left the region, and the lent ones are used
  again. In the region the same number can therefore be another ion in the next output.

### What the boundaries do to tilted sheets

Field and sheets cross the boundaries in x, which those of the facing sheet do not:

- **New slabs** carry their part of both sheets. What comes in at `x_max` is in
  equilibrium like the sheets loaded at the start ([test 4
  below](#tests-of-the-tilted-sheets)).
- **The `MATCH` layer** relaxes to the profile at each node, which depends on y and
  includes the field normal to the boundary. Its damping of the mean of `E_y` stays
  right, since that mean never enters `div E`; it needs the whole y extent on every rank
  (`decomposition = [-1, 1]`). But it absorbs less than in front of a facing sheet.
  Waves that run along `B` reach it head-on, with both polarisations, and with sheets
  along x `E_y` of a wave that is symmetric about them has opposite signs on their two
  sides, so no mean. How much it reflects has not been tested.
- **It leaves `div B` in the plasma**, as with a facing sheet (see [Open
  points](#open-points)), because it damps `B_x` and `B_y` separately. This is small as
  long as what reaches the layer is close to the profile. In test 4 `div B` is 6e-3
  `B0/d_e` rms in the plasma that came in (2e-5 elsewhere), and the field that goes with
  it 0.5% of `B0`. In the short window of test 5 many ions from the shock reach the
  layer, and they come to 3e-2 `B0/d_e` and 12% of `B0` (without sheets, in
  `gpu_test_oblique.toml` of `shock_piston`, to 9e-3 `B0/d_e` and 0.7%). Keep the layer
  out of reach of the shock.
- **The refresh band.** Field lines cross it, so ions reflected at the shock can run
  into it. It turns them into plasma at rest, which comes on top of the plasma of the
  slabs and reaches the shock later. `compensate_stopped_ions = true` takes one
  electron-ion pair out of the next slab for each of them, in the same row of cells.
  Turn it on from `tilt = 45` on. Background and Harris pairs count alike, since the
  band draws all momenta anew from the local mixture. Do not let the band spare these
  ions, and do not turn it off: `REFLECT` would then send them back to the shock, which
  reflects them again. In a 1D test of `shock_piston` (`theta_Bn = 15`, 64 `d_i`
  window), turning it off made 208 ions above 20 times the energy of an ion at the
  piston speed by 26/`Omega_ci`, where a long box has none.
- **`CONDUCTOR` at `x_min`** sets `B_x` to zero on the wall and mirrors it with the
  opposite sign in the ghost cells. Plasma within two cells of `x_min` would feel that,
  so the window lag has to stay on. Behind the piston there is no plasma to carry the
  current of the sheets, so a long empty gap (fixed box) will not hold this field; use
  the moving window. Next to the piston the sheets lose more flux than elsewhere (in
  test 4 within about 7 `d_e`); `shock` and `tearing` leave that plasma out.
- **A current along x** ends at `x_max`, since the particles are reflected there. So the
  field can only be turned out of the plane with the [reload region](#the-reload-region).

The window has to hold the ions that run ahead of the shock along `B`. In 1D runs of
`shock_piston` (`theta_Bn` = 15 to 45, no sheets, `ppc0 = 64`) the first ones need
110-120 `d_i` of box ahead of the shock at 30/`Omega_ci`, and another 2-4 `d_i` per
1/`Omega_ci` (the whole box 4-6, since the downstream grows too). In 2D they should get
further: plan a box of 200 `d_i` for 30/`Omega_ci`. See [Oblique
shocks](../shock_piston/README.md#oblique-and-quasi-parallel-shocks) there.

### Tests of the tilted sheets

On a laptop, with S3 shapes, the Esirkepov deposit, 2 filter passes, 3 cells per `d_e`,
`L = 0.5 d_i` = 2.5 `d_e`, `n_cs = n0` and the plasma of the other tests, unless given.
The runs are in `~/entity_output/shock_csheet_tilted/`.

**1. Nothing else has changed.** `"facing"` and `"none"` give the output of this pgen
before the tilted sheets, bit for bit on one thread: three 1D and two 2D runs, 57.7
million values. With `"none"` and a uniform upstream, `gpu_test_oblique.toml` of
`shock_piston` (`theta_Bn = 30`, `compensate_stopped_ions`, times of the last reflection
off the piston; 9924 pairs left out) gives the output of that pgen bit for bit as well
(85 million values), and with `seed = 1` the statistics and the 65 lines "stopped ions"
of an earlier run of it, all that is left of that run. With `clock` and `reload_width`
off, the output is again the same as before they were added: nine runs, among them tilted
ones, with stopped ions, and restarts, 300 million values.

**2. The loaded state** follows the derivation. One step with `ppc0 = 512`, `D` = 10.4
to 10.7 `L`; means over the plasma within 1 `d_e` of the centre of both sheets, and for
the pressure also beyond 4 `L` [1e-3, as in test 1]:

| `tilt` | density of the ions [`n0`] | `J_z` of the particles | total pressure, centre | total pressure, far |
| --- | --- | --- | --- | --- |
| derived | 1.945-1.951 | 18.89-19.02 | 7.460 | 7.468 |
| 30 | 1.9493 ± 0.0012 (1.9499) | 19.09 ± 0.05 (19.00) | 7.465 ± 0.009 | 7.467 ± 0.005 |
| 45 | 1.9438 ± 0.0014 (1.9446) | 18.80 ± 0.06 (18.89) | 7.458 ± 0.010 | 7.465 ± 0.005 |
| 70 | 1.9498 ± 0.0016 (1.9501) | 19.05 ± 0.07 (19.00) | 7.454 ± 0.012 | 7.476 ± 0.006 |
| 90 | 1.9514 ± 0.0017 (1.9511) | 19.01 ± 0.07 (19.02) | 7.452 ± 0.013 | 7.461 ± 0.007 |

(In brackets the derived value for the cells averaged over. The derived pressures
include the 1.25% by which entity loads electrons too cold, see test 1.) A run with
everything changed (`tilt = 70`, `L = 2`, `n_cs = 2`, `Bg = 0.5`, `Bmag = 1.2`,
`temperature_ratio = 2`, `x_cs = 7.3`) agrees as well. `|div B|` is at most 2e-5
`B0/d_e`, which is round-off, also across the periodic edge in y; only the first column
at `x_min` differs (1.5 to 3.4 `B0/d_e`, `CONDUCTOR`).

With [`clock`](#field-and-current-turned-about-the-normal-clock), the same for `tilt`,
`clock` = 30, 90; 60, 90; 60, 45; 45, 30; 90, 60 and a run with everything changed (70, 35
and the other values above): every component of `B` is within 2.2e-5 `B0` of the formula and
`|div B|` at most 1.2e-5 `B0/d_e`. In the first five the density is 1.944 to 1.951 `n0`
(derived 1.945 to 1.951), the current along `e` 18.80 to 19.05 (18.89 to 19.02) with errors
of 0.05 to 0.07, that along the other two directions 0 to 0.09, and the total pressure 7.44
to 7.47 at the centre (7.460) and 7.46 to 7.47 beyond 4 `L` (7.468).

**3. At rest the sheets hold.** `tilt = 90`, x and y periodic, no piston: 50 x 500 cells
(10 x 100 `d_e`, 5 cells per `d_e`), `L = 1 d_i`, `D = 10 L`, `ppc0 = 64`, 4/`Omega_ci`
(30 min on 3 threads). `shock_csheet.py equilibrium`, averages over both sheets and over
the first and the last 1/`Omega_ci`; for comparison test 1 (1D, `ppc0 = 512`,
12/`Omega_ci`):

| change | `Bg = 0` | `Bg = 0.5` | test 1: `Bg = 0`; `Bg = 0.5` (`ppc0 = 128`) |
| --- | --- | --- | --- |
| position of the null | +0.01, -0.01 `d_e` | +0.01, -0.02 `d_e` | +0.11; +0.09 `d_e` |
| half-width of `B_y` (tanh fit) | -0.1% | +0.1% | +0.6%; -2.6% |
| half-width of `n_i` (sech^2 fit) | +1.0% | +0.6% | +3.8%; +3.8% |
| `n_i` peak above the background | -0.6% | -0.4% | -3.2%; -0.4% |
| `T_e` at the centre | +0.7% | +0.7% | -0.3%; +3.8% |
| reconnected flux, largest [`B0 d_e`] | 0.04 | 0.05 | – |

The box is only 10 `d_e` long along the sheets, too short for them to tear. Those of test 8
with `clock = 0`, 50 `L` long, do not within 10/`Omega_ci`, and on Hortense those of
[`csheet_equilibrium_tilt90.toml`](#runs-for-lumi-and-hortense-tilted-sheets), 20 `L` long,
not within 30/`Omega_ci` either: at most 0.10 `B0 d_e` reconnected, no islands.

**4. A shock into sheets at 45 deg.** 360 x 252 cells (a window of 24 x 16.8 `d_i`), `D`
= 29.7 `d_e` = 11.9 `L`, `ppc0 = 16`, to 3/`Omega_ci` (16 min on 3 threads). Figures:
[`figures/tilted_shock.png`](figures/tilted_shock.png),
[`figures/tilted_tearing.png`](figures/tilted_tearing.png). Expected: what a separate,
simpler implementation gave before. The sheets "that came in" are those of the slabs,
more than 10 `d_e` ahead of the front.

| | expected | one process | 4 ranks | restarted at 1.5/`Omega_ci` |
| --- | --- | --- | --- | --- |
| front of `n_i` averaged over y, t > 1/`Omega_ci` [`v_p`] | 1.29 | 1.29 ± 0.02 | 1.29 ± 0.02 | 1.24 ± 0.01 |
| half-width of the sheets that came in [`d_e`] (derived 2.50; loaded 2.54) | 2.57 | 2.56 | 2.55 | 2.54 |
| their `n_i` within 1 `d_e` of the centre [`n0`] (derived 1.95; loaded 1.96) | 1.99 | 1.97 | 1.97 | 1.97 |
| their `J_z` there [1e-3 `q0 n0 c`] (derived 19.0; loaded 19.0) | 19.1 | 19.0 | 19.3 | 19.1 |
| shocked density against itself `L_y / 2` further on: correlation | 0.84 | 0.84 | 0.80 | 0.82 |
| particle number off by | – | 0 in 30 outputs | 0 in 30 outputs | 0 in 14 outputs |
| residual of Gauss's law, largest change [`n_e0`] | – | 5e-6 | 5e-6 | 5e-6 |

(Restarted run: from 1.6/`Omega_ci` on. In the same period the uninterrupted one gives
1.24 `v_p` and 0.82 as well, and the two fronts stay within 0.01 `d_e` of each other,
although the slabs that follow the restart have other random numbers.)

The correlation shows that the shock treats both polarities alike, as it has to: a
mirror image in z turns one into the other. It depends on where the islands form, which
the noise decides: one more run with `seed = 1` gives 0.88, so 0.84 ± 0.04 in all; its
front (1.30 `v_p`) and its sheets agree with the others. Followed row by row, the front
moves at 1.42 `v_p` and is uneven along y by 4 `d_e` rms.

- **Ahead of the front** the sheets have no islands. Their reconnected flux stays below
  0.7 `B0 d_e`, and it is down to that of the loaded sheets only some 20 `d_e` ahead.
- **Behind it** they tear about 0.5/`Omega_ci` after it has passed: some 3 islands per
  100 `d_e` of loaded sheet, of 0.6 `B0 d_e` each at first and 0.8 to 1.7 after
  2/`Omega_ci`, when they are 6 to 7 `d_e` wide. The reconnected flux of a sheet reaches
  1.7 to 8.3 `B0 d_e` by the end (three runs with different random numbers, two sheets
  each).

**4b. The same with a guide field.** Test 4 with `Bg = 0.5`, on 4 ranks: between the
sheets `B` is 1.118 `B0` and at 51 deg to x instead of 45.

| | `Bg = 0` (4 ranks) | `Bg = 0.5` |
| --- | --- | --- |
| front, mean over the rows, t > 1/`Omega_ci` [`v_p`] (MHD: 1% faster with the guide field) | 1.42 ± 0.01 | 1.42 ± 0.03 |
| front of `n_i` averaged over y [`v_p`] | 1.29 ± 0.02 | 1.37 ± 0.01 |
| how uneven the front is along y, 2.5-3/`Omega_ci` [`d_e` rms] | 5.5 | 1.4 |
| half-width of the sheets that came in [`d_e`] (loaded 2.54) | 2.55 | 2.55 |
| their `n_i` [`n0`]; `J_z` [1e-3 `q0 n0 c`] within 1 `d_e` of the centre (derived 1.95; 19.0) | 1.97; 19.3 | 1.94; 18.8 |
| `B_z` there [`B0`] | 0.00 | 0.50 |
| `n_i`, `abs(B)`, `T_i`, `T_e` behind the front | 3.0; 1.78; 10.8; 2.5 | 3.0; 2.35; 10.1; 2.5 |
| islands per 100 `d_e` of loaded sheet, 0.5-1 and 1-2/`Omega_ci` after the front has passed | 3.2; 4.0 | 0.9; 3.0 |
| flux that a null line has lost by then, at most [`B0 d_e`] | 6.4; 8.7 | 1.2; 2.0 |
| particle number off by; residual of Gauss's law, largest change [`n_e0`] | 0 in 30 outputs; 5e-6 | 0 in 30 outputs; 5e-6 |

Sheets with a guide field come in at `x_max` as well as those without. The front is as
fast, but it becomes even along y again instead of more and more uneven, and that is what
makes the y-average reach 2 `n0` further ahead. Behind the front the sheets tear with a
guide field too, but later and less, as in [test
3](#3-does-the-swept-up-sheet-tear-small-2d).

**5. Stopped ions.** The shock at 60 deg in a window of only 12 x 12.8 `d_i` (180 x 192
cells, `D` = 27.7 `d_e` = 11.1 `L`, `ppc0 = 32`, to 4/`Omega_ci`:
`gpu_test_tilted.toml`). Many ions reach the band, far more than in any run with a
proper window: with the switch on 26% of the pairs that came in are left out.

| | switch off | switch on | on, 4 ranks | on, 4 ranks, restarted at 2/`Omega_ci` |
| --- | --- | --- | --- | --- |
| particle number off by | 0 in 19 outputs | 0 in 19 outputs | 0 in 40 outputs | 0 in 20 outputs |
| pairs left out | – | 235,166 | 239,384 | 205,131, after 33,982 |
| Gauss's law: residual [`n_e0` rms] | 0.014 | 0.014 | 0.014 | 0.014 |
| Gauss's law: largest change anywhere [`n_e0`] | 6.3e-6 | 5.2e-6 | 6.3e-6 | 5.6e-6 |
| front of `n_i` averaged over y [`v_p`] | 1.24 | 1.19 | 1.18 | 0.93 (from 2/`Omega_ci` on) |
| `n_i` just ahead of the band / loaded there, t > 2 | 2.11 | 1.83 | 1.84 | 1.84 |

(The residual comes in at the `x_max` edge with every slab and then stays as it is, see
[Moving window](../shock_piston/README.md#moving-window): what counts is that it does
not change.) Without the switch the stopped ions come on top of the slabs, and the front
is faster. The restarted run follows the one it continues: the fronts differ by 0.00 ±
0.03 `d_e` (also 0.93 `v_p` in this period), and the pairs left out add up to the same
number within 0.1%. At times up to 600 ions had to wait for a later slab, because there
were too few pairs in their rows; at the end at most one was left. A restart forgets
those that wait (80 here).

**6. The analysis.** `tearing` was tried on made-up fields: chains of islands of known
size on both sheets at 30, 45, 60, 75 and 90 deg, as loaded and compressed three times
along x, with noise and with a field whose `div B` is not zero (10% of `B0` rms each).
It finds every island, at its place to 1 `d_e`, with its flux and width to 2%. On the
facing sheet of [test 3](#3-does-the-swept-up-sheet-tear-small-2d) it gives the numbers
above; in the full table nothing changes by more than 0.02 `B0 d_e`, since it now takes
`A_z` from the curl of `B`. `acceleration.py` gives the same tables and figures as
before for three runs of `shock_piston` (1D at 30 and 60 deg, 2D at 30 deg). An output
of the size of the LUMI runs takes `tearing` about a second.

With `clock` = 45 and 60, without and with a guide field of 0.3 to 0.5 `B0`, `tearing` finds
all islands of the same kind, to 3 `d_e`, with their flux to 2.5%; at `clock = 90` it finds
the loss of a made-up decay of `B_z` to 0.3%. For five runs without `clock` (facing and
tilted, shocks and at rest) the nine reports of the four commands are the same, character by
character, as those of the script before this was added.

**7. The input.** 25 wrong or unusual inputs, and 13 more with `clock` and `reload_width`:
each one is refused with its message, or accepted, as it should be.

**8. At rest with the current in the plane** (`tilt = 90`, `clock = 90`). Without piston,
periodic in x and y, `ppc0 = 16`: sheets of `L = 0.5 d_i` in a box of 126 x 52 `d_e` and
of `L = 1 d_i` in one of 252 x 104 `d_e`, each as long as four waves with `k L = 0.5`.
Figure: [`figures/at_rest_clock90.png`](figures/at_rest_clock90.png). Means over both
sheets; the centre is within `L / 2` of the null line of `B_z`, outside is beyond 4 `L`:

| | loaded | t = 1/`Omega_ci` | 2 | 5 | 10 | 15 | 20 | 30 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **`L = 0.5 d_i`**: half-width along the null line [`L`] | 1.00 | 1.03 | 1.08 | 1.16 | 1.31 | - | - | - |
| null line, rms about its mean [`L`] | 0.00 | 0.03 | 0.04 | 0.08 | 0.26 | - | - | - |
| `n_i` at the centre [`n0`] | 1.91 | 1.87 | 1.82 | 1.75 | 1.66 | - | - | - |
| `T_e` there [1e-3 `m_e c^2`] | 3.80 | 3.99 | 4.13 | 4.44 | 4.66 | - | - | - |
| `T_i` there | 4.62 | 4.60 | 4.62 | 4.63 | 4.68 | - | - | - |
| `E_x`, `E_y` there; outside [1e-3 `B0` rms] | - | 71; 79 | 73; 81 | 77; 83 | 84; 85 | - | - | - |
| `B` about its mean there; outside | - | 52; 49 | 56; 49 | 80; 50 | 187; 52 | - | - | - |
| **`L = 1 d_i`**: half-width along the null line [`L`] | 1.00 | 1.00 | 1.01 | 1.04 | 1.07 | 1.10 | 1.14 | 1.22 |
| null line, rms about its mean [`L`] | 0.00 | 0.02 | 0.02 | 0.03 | 0.05 | 0.08 | 0.12 | 0.26 |
| `n_i` at the centre [`n0`] | 1.92 | 1.92 | 1.89 | 1.85 | 1.80 | 1.77 | 1.74 | 1.68 |
| `T_e` there [1e-3 `m_e c^2`] | 3.76 | 3.84 | 3.90 | 4.03 | 4.19 | 4.29 | 4.36 | 4.49 |
| `T_i` there | 4.00 | 4.00 | 4.00 | 4.02 | 4.06 | 4.10 | 4.15 | 4.24 |
| `E_x`, `E_y` there; outside [1e-3 `B0` rms] | - | 70; 80 | 71; 82 | 75; 84 | 78; 85 | 81; 86 | 82; 87 | 85; 88 |
| `B` about its mean there; outside | - | 49; 49 | 50; 49 | 53; 50 | 64; 52 | 81; 52 | 112; 54 | 194; 54 |

- **They kink.** The null line begins to swing, and the swing grows exponentially: with
  `L = 0.5 d_i` at 0.31 `Omega_ci` for `k L` = 0.5 to 0.9 (from 4 to 10/`Omega_ci`), with
  `L = 1 d_i` at 0.12 `Omega_ci` for `k L` = 0.5 to 1.5 (from 5 to 20/`Omega_ci`) and at
  0.08 `Omega_ci` after that.
- **The kink is an instability; most of the slow widening is noise.** With twice the
  particles (`L = 0.5 d_i`) the kink grows as fast, at 0.33 `Omega_ci`, and gets as
  strong. The fluctuations of `E` are 0.7 times as strong at all times, as those of noise
  have to be. The widening along the null line is 0.58 times as large, the rise of `T_e`
  0.7 times: if the part of the noise goes as 1/`ppc0`, it makes 26 of the 31% and 13 of
  the 23% after 10/`Omega_ci`.
- **`E`** fluctuates in and next to the sheets as in the plasma outside, at any time.
  Lower-hybrid waves at their flanks, if there are any, stay below the noise.
- **Without a current in the plane** (`clock = 0`) the sheets neither kink nor tear in
  10/`Omega_ci`: the null line swings by 0.02 to 0.03 `L` all the time, and the flux along
  it stays in the noise. With `L` = 0.5 and 1 `d_i` they widen by 9 and 2%, instead of 31
  and 7%, and `T_e` rises by 8 and 5%, instead of 23 and 11%. A likely reason is that the
  noise of `E_x` and `E_y` brakes electrons that drift in the plane, like a resistivity,
  but not those that drift across it. (The widening then goes as `t / L^2`; with
  `L = 1 d_i` it is indeed 4 times smaller after the same time.)

| | `L = 0.5 d_i`, `clock = 90` | `L = 0.5 d_i`, `clock = 90`, `ppc0 = 32` | `L = 0.5 d_i`, `clock = 0` | `L = 1 d_i`, `clock = 90` | `L = 1 d_i`, `clock = 0` |
| --- | --- | --- | --- | --- | --- |
| half-width along the null line [`L`] | 1.31 | 1.18 | 1.09 | 1.07 | 1.02 |
| null line, rms about its mean [`L`] | 0.26 | 0.24 | 0.03 | 0.05 | 0.02 |
| `n_i` at the centre [`n0`] | 1.66 | 1.73 | 1.83 | 1.80 | 1.87 |
| `T_e` there [1e-3 `m_e c^2`] | 4.66 | 4.41 | 4.09 | 4.19 | 3.95 |
| `T_i` there | 4.68 | 4.65 | 4.70 | 4.06 | 4.05 |
| `E_x`, `E_y` there; outside [1e-3 `B0` rms] | 84; 85 | 55; 59 | 77; 85 | 78; 85 | 75; 85 |
| `B` about its mean there; outside | 187; 52 | 182; 35 | 55; 52 | 64; 52 | 52; 52 |

**Which `L` is safe.** In the long runs a sheet waits for up to 30/`Omega_ci`. They have
11 times as many particles per `d_e^2` as this test, so noise 3.3 times weaker, and a kink
that starts as much smaller. With `L = 1 d_i` the null line should then swing by about 0.1
`L` after 30/`Omega_ci`, instead of 0.26 `L` here, and the sheet should be about 5% wider,
instead of 22%, if the widening divides into noise and the rest as with `L = 0.5 d_i`.
That is safe. With `L = 0.5 d_i` the swing passes 0.1 `L` after 6/`Omega_ci` here and
after about 10 in the long runs: not safe.

**9. The reload region.** `L = 2.5`, a window of 360 columns (120 `d_e`), `ppc0 = 16`, to
3/`Omega_ci`, on 6 or 8 ranks that are balanced every 20 steps and sorted every 50;
`reload_width = 13.33`, 1.2 times the 11.11 `d_e` that light goes between two shifts.

*A current through `x_max`.* The sheets that came in, 20 to 40 `d_e` from `x_max` and more
than 10 `d_e` ahead of the front, at 1.1 to 2.9/`Omega_ci`: those with `p = +1`, then
those with `p = -1`. For comparison two runs without the region, which now stop with a
message:

| | derived | `tilt = 60`, `clock = 90` | `tilt = 30`, `clock = 90` | `tilt = 60`, `clock = 45`, `Bg = 0.5` | no region: `tilt = 60`, `clock = 90` | no region: `tilt = 30`, `clock = 90` |
| --- | --- | --- | --- | --- | --- | --- |
| half-width [`d_e`] | 2.50 | 2.58; 2.47 | 2.61; 2.55 | 2.54; 2.55 | 3.90; 3.59 | 3.03; 2.93 |
| `n_i` within 1 `d_e` of the centre [`n0`] | 1.95 | 1.93; 1.90 | 1.92; 1.91 | 1.92; 1.93 | 2.08; 1.71 | 1.86; 1.68 |
| `n_e` there | 1.95 | 1.93; 1.90 | 1.92; 1.91 | 1.92; 1.93 | 1.69; 2.11 | 1.63; 1.92 |
| current there [1e-3 `q0 n0 c`] | 19.0 | 18.7; 19.6 | 18.6; 19.0 | 18.8; 18.8 | 11.8; 12.9 | 15.1; 15.4 |
| `T_e` there [1e-3 `m_e c^2`] | 3.82 | 3.87; 4.71 | 3.88; 3.97 | 3.81; 3.94 | 4.24; 4.84 | 4.04; 4.21 |
| `E_x`, `E_y`, `E_z` in them [1e-3 `B0` rms] | – | 64, 62, 12 | 55, 56, 13 | 55, 54, 19 | 295, 69, 22 | 159, 61, 22 |
| the same in sheets of the start, same times | – | 67, 64, 14 | 56, 57, 15 | 56, 55, 20 | 147, 68, 23 | 87, 59, 22 |
| residual of Gauss's law in plasma that came in [`n_e0` rms] | – | 1e-4 (on 8 ranks) | 1e-6 | 1e-6 | 0.17 | 0.10 |
| particle number off by | – | 0 in 30 outputs | 0 in 30 outputs | 0 in 30 outputs |  |  |

Width, density and current are within 4.4% of the derived ones in every sheet. `T_e` in
the sheets with `p = -1` at `clock = 90` is higher, because electrons from the shock run
up these sheets. Gauss's law holds to the precision of the numbers, 1e-6, on 6 ranks. On 8
the last rank is narrower than the `MATCH` layer. entity did not apply the layer to the
ghost cells at a border between two ranks inside it, and this leaves up to 1e-3 `n_e0` in
one column per shift, with and without the region. That is harmless (the charge fluctuates
by 0.03 `n_e0`). In this branch it is corrected since 51e99792 (1e-6 on 8 ranks too), in
the `src/` on Hortense not.

*No current through `x_max`.* [Tests 4 and 5](#tests-of-the-tilted-sheets) with the
region, against the same runs with the refresh band and, for test 5,
`compensate_stopped_ions`. In test 5 (`tilt = 60`, a window of 60 `d_e`, to 4/`Omega_ci`)
many ions from the shock reach `x_max`; its sheets are those 21 to 30 `d_e` from there, in
the three outputs before these ions fill the box.

| | test 4: band | test 4: region | test 5: band | test 5: region |
| --- | --- | --- | --- | --- |
| front of `n_i` averaged over y; over the rows [`v_p`] | 1.29 ± 0.02; 1.42 ± 0.01 | 1.29 ± 0.02; 1.42 ± 0.01 | 1.18 ± 0.10; 1.24 ± 0.08 | 1.22 ± 0.06; 1.28 ± 0.04 |
| `n_i` [`n0`], `T_i`, `T_e` [`T0`] behind it | 2.98, 10.9, 2.51 | 2.98, 10.9, 2.51 | 3.19, 10.8, 2.73 | 3.01, 11.0, 2.68 |
| sheets that came in: half-width [`d_e`] | 2.48; 2.52 | 2.52; 2.51 | 2.54; 2.53 | 2.54; 2.51 |
| `n_i` within 1 `d_e` of the centre [`n0`] | 1.94; 1.95 | 1.93; 1.92 | 1.97; 1.98 | 1.97; 1.96 |
| current there [1e-3 `q0 n0 c`] | 19.0; 18.5 | 18.7; 18.9 | 17.4 ± 1.4; 18.6 ± 1.9 | 19.5 ± 1.8; 21.5 ± 1.7 |
| `T_e` there [1e-3 `m_e c^2`] | 3.85; 3.83 | 3.83; 3.81 | 4.40; 4.58 | 4.47; 4.55 |
| `E_x`, `E_y`, `E_z` between the sheets [1e-3 `B0` rms] | 63, 62, 29 | 59, 59, 22 | 58, 53, 23 | 57, 44, 13 |
| `T_e` between the sheets [1e-3 `m_e c^2`] | 4.95 | 4.88 | 6.45 | 6.14 |
| density within 8 `d_e` of `x_max` over that loaded, lowest mean over 0.5/`Omega_ci` | 1.00 | 1.00 | 0.54 | 1.00 |
| residual of Gauss's law in plasma that came in [`n_e0` rms] | 0.019 | 1e-4 | 0.014 | 4e-4 |
| particle number off by | 0 in 30 outputs | 0 in 30 outputs | 2 in 40 outputs (rounding at the start) | 0 in 40 outputs |

The shock and the sheets are the same within their scatter; what comes in is cleaner. (In
plasma of the start of the same age `E_x`, `E_y`, `E_z` are 55, 55, 22 in test 4.)

*Width.* `tilt = 60`, `clock = 90` with regions of 0.5, 1, 1.2 and 1.5 times `3 dx / v_p`:

| `reload_width` over `3 dx / v_p` | 0.5 | 1 | 1.2 | 1.5 |
| --- | --- | --- | --- | --- |
| half-width [`d_e`] | 2.56; 2.51 | 2.56; 2.51 | 2.58; 2.47 | 2.56; 2.42 |
| `n_i` within 1 `d_e` of the centre [`n0`] | 1.90; 1.89 | 1.93; 1.90 | 1.93; 1.90 | 1.94; 1.93 |
| `n_e` there | 1.90; 1.90 | 1.93; 1.90 | 1.93; 1.90 | 1.94; 1.92 |
| current there [1e-3 `q0 n0 c`] | 18.9; 19.4 | 18.8; 19.0 | 18.7; 19.6 | 18.5; 19.6 |
| `E_x`, `E_y`, `E_z` between the sheets [1e-3 `B0` rms] | 56, 57, 12 | 58, 58, 12 | 59, 60, 14 | 66, 62, 20 |
| `T_e` between the sheets [1e-3 `m_e c^2`]; the same in plasma of the start | 4.52; 4.86 | 4.77; 4.87 | 4.82; 4.86 | 4.87; 4.87 |
| front of `n_i` averaged over y; over the rows [`v_p`] | 1.33; 1.37 | 1.33; 1.37 | 1.34; 1.36 | 1.34; 1.36 |
| particle number off by, in 30 outputs | 0 | 0 | 0 | 0 |

The shock is the same at every width, and the sheets are within 3.3% of the derived ones.
A narrow region does let a cooling of the electrons through: the `MATCH` layer, 20 `d_e`
wide, absorbs the waves of the plasma's own noise. That gets weaker with more particles.
In a window of 60 `d_e` without sheets, with the resolution, `ppc0 = 64` and
`reload_width = 8.0` of the long runs, `T_e` of what comes in is 4.87, against 4.95 as
loaded and 4.90 in plasma of the start; with `ppc0 = 16` it is 4.70, against 4.96 and
4.79.

*Restart.* The run with 1.5 times the width again from its checkpoint at 1.5/`Omega_ci`,
on 8 balanced ranks: over the same times its sheets are 2.58; 2.42 `d_e` wide, against
2.55; 2.41 in the run that it continues, the fronts differ by 0.0 ± 0.1 `d_e`, and the
particle number is off by 0 in 14 outputs. All 711,807 followed ions that had left the
region by 1.4/`Omega_ci` are found again at 2.8/`Omega_ci`, none faster than 0.25 c.

*Region on two ranks.* On 16 ranks the last one has 22 columns and the region 40. Over the
first seven shifts the noise ahead of the region is that of a run on one process, the
particle number is off by 0 in 9 outputs, and of the followed ions that have left the
region none is mixed up.

*Without tilted sheets.* `"none"` and `"facing"` with the same region (360 x 96 cells, 6
ranks): in plasma that came in the density is within 0.5% of the loaded one, `T_e` within
1% and `E` within a few percent of plasma of the start; the residual of Gauss's law is
1e-6 `n_e0`, and the particle number is off by 0 in 30 outputs.

**Not tested:** GPUs; 3D (the reload region refuses it); how much the `MATCH` layer
reflects; `clock` with a shock for longer than 3/`Omega_ci`.

### Where the sheets meet the front: `crossing`

In tilted runs the sheets do not reach the front all at once. At every moment each of them
crosses it at one point per height of the box, and that point moves along the front,
towards -y, at `v_sh cot(tilt)` (`tilt = 90`: it stays where it is).
`shock_csheet.py crossing` averages around these points:

```bash
python shock_csheet.py crossing shock_csheet_tilt60 --control phaseC_s3_c5_window_th30_ly40
```

- **The points.** In every output, from `--tform` on: where the null line of a sheet,
  followed from upstream, reaches the front of its row (both as in `shock` and `tearing`).
  The table compares their speed along y with that of the front times `cot(tilt)`, and the
  place of the null there with the place where the sheet was loaded.
- **The plasma.** Density, `B`, bulk velocity, temperatures, `J_z` and the ions above 10
  `E_p`, as a map in `x - x_front` (the front of each row) and `y - y_cross`, and as a
  table for the plasma 1 to 6 `d_i` behind the front, with the place of the front itself.
  The two sheets are mirror images of each other (z to -z), so `B_x`, `B_y`, `J_z` and
  `V_z` are multiplied by the polarity `p` of the sheet, and both are averaged together.
  With [`clock`](#field-and-current-turned-about-the-normal-clock) they are not: each has
  its own maps and tables then, and the current is that along the current of the sheet.
- **The ions** that are followed by number, in the groups and with the definitions of
  `acceleration.py` (group shock): where along the front, from the nearest crossing point,
  an ion first meets it, and for each of 11 bins the share of these ions that leave the
  front upstream at least once, twice and three times, and that reach 10 `E_p`.
- **Errors** come from the scatter between blocks of 2/`Omega_ci` and between the two
  sheets. The last row of a table is `chi^2` per degree of freedom of the differences
  between the bins: about 1 if there is nothing but noise.
- **`--control`** takes a run without sheets and treats it in the same way, with the
  points where sheets of the same tilt would meet its front. There everything should come
  out flat. Its box may be less high than that of the run with sheets. Its tables then
  reach less far along the front: with `shock_csheet_none_th90.toml` 5 `d_i` from the
  points, in `tilt60_clock90` 11.5.

**Tests.**

- *Made-up data with a known answer*: 31 outputs with 139,000 ions, a front that moves and
  is uneven by 0.8 `d_i`, and a front, density, temperature and shares of the ions that
  depend on the distance from the crossing point. All ions are found again, and the share
  of all that leave upstream comes out exact.

  | tilt | points off by, mean and most [`d_e`] | speed along y, found; true [c] | front [`d_i`], `n_i` [`n0`], `T_i` [`T0`] off by, rms of 11 bins | share that leaves upstream, off by, rms of 11 bins (true: 5-32%) |
  | --- | --- | --- | --- | --- |
  | 30 | 2.7; 4.5 | -0.2336; -0.2338 | 0.08; 0.11; 0.24 | 3.3% |
  | 60 | 0.9; 1.7 | -0.0779; -0.0779 | 0.04; 0.04; 0.08 | 1.1% |
  | 90 | 0.1; 0.5 | 0; 0 | 0.03; 0.02; 0.02 | 0.1% |

  The points are off because the front of a row (density averaged over 5 `d_e`) is found
  1.6 `d_e` behind the jump: that times `cot(tilt)`. At 30 deg this is 0.3 bins, and it
  moves all profiles by as much. The same data without any dependence on the distance come
  out flat: `chi^2` is 0.5-1.5 at 60 deg and 0.3-1.1 at 30 deg, for the four shares.

- *Runs without sheets*: test 5 of the tilted sheets with `csheet_geometry = "none"`, `B`
  at 30 deg to x in the plane and the same box, with the points of imaginary sheets at 60
  deg. Two runs with different random numbers taken together, 970,000 ions, 12 blocks; for
  comparison the run with sheets (4 ranks; 520,000 ions, 6 blocks). "By chance": how often
  `chi^2` gets larger when the blocks are shifted against each other at random.

  | | no sheets: 11 bins | `chi^2` | by chance | with sheets: 11 bins | `chi^2` | by chance |
  | --- | --- | --- | --- | --- | --- | --- |
  | front less its mean [`d_i`] | -0.04 to 0.03 | 0.9 | 49% | -0.3 to 0.3 | 0.6 | 48% |
  | `n_i` [`n0`] | 2.64 to 2.73 | 1.2 | 35% | 2.90 to 3.56 | 14 | 0.1% |
  | `abs(B)` [`B0`] | 2.15 to 2.18 | 1.0 | 44% | 1.44 to 1.71 | 1.5 | 27% |
  | `V_x` [`v_p`] | 0.91 to 0.93 | 0.9 | 57% | 0.86 to 0.94 | 1.0 | 38% |
  | `V_y` [`v_p`] | -0.09 to -0.07 | 1.5 | 28% | -0.02 to 0.05 | 2.5 | 7% |
  | `V_z` [`v_p`] | -0.17 to -0.14 | 1.1 | 41% | -0.18 to 0.20 | 28 | 0.1% |
  | `T_i` [`T0`] | 9.1 to 9.2 | 1.0 | 48% | 10.4 to 11.1 | 2.2 | 11% |
  | `T_e` [`T0`] | 2.55 to 2.61 | 1.9 | 16% | 2.78 to 3.05 | 1.8 | 21% |
  | ions that leave upstream | 0.6 to 0.9% | 1.1 | 38% | 0.1 to 4.5% | 2.0 | 7% |

  Without sheets everything is flat. In one of the two runs alone the last line is not
  (`chi^2` 1.8; by chance 1%): one burst of ions that left at two places half a box apart.
  So do not trust a single `chi^2` near 2 from so few blocks. The long runs have 28. With
  the sheets the plasma behind the front is up to 20% denser where a sheet has just gone
  through it (`y - y_cross` of 0.6 to 1.7 `d_i`), and `V_z` changes sign across the
  sheets, as the field does.
- The points move along the front at -0.69 `v_p` in test 5 and -1.30 in test 4; the front
  times `cot(tilt)` gives -0.72 and -1.42.

- `tilt60_clock90` with `none_th90` as `--control`, both cut down to 24 `d_i`, 3 cells per
  `d_e`, `ppc0 = 16` and 3/`Omega_ci`: without sheets everything is flat again (`n_i` 2.71
  to 2.78 `n0`, `abs(B)` 2.62 to 2.68 `B0`, `T_i` 11.3 to 11.7 `T0`), with them `n_i` goes
  from 2.4 to 3.9. `acceleration.py` takes the two runs as well.

No ion of these short runs leaves the front twice or reaches 10 `E_p`, so those columns
have only been tested on made-up data.

### Runs for LUMI and Hortense, tilted sheets

Of these only the sheets at rest (item 2) have run to the end so far, on Hortense. All
others were started locally, with `ppc0 = 2`: fields and Harris pairs are as derived. The
shocks ran for two shifts of the window with balancing and sorting on, on 8 ranks and on
32 or 64 (`tilt60_clock90` and `none_th90`: for three, on 32), and the particle number is
exact in the first, the middle and the last step. Nothing of this pgen has been tested on
GPUs. Build it with `-D deposit=esirkepov -D shape_order=3`; the pgen does not check that.
In this order:

1. **`gpu_test_tilted.toml`**, on one GPU and on four: the shock at `tilt = 60` on a
   coarser grid (180 x 192 cells, 3 per `d_e`, `L = 0.5 d_i`, `ppc0 = 32`), up to
   4/`Omega_ci`, in a window of 12 `d_i`, so short that many ions reach the band at
   `x_max`.
2. **`csheet_equilibrium_tilt90.toml`** and **`csheet_equilibrium_tilt90_L10.toml`**: the
   sheets at rest, `L` = 1 and 2 `d_i`, 20 and 10 `L` apart, in boxes of 20 x 40 and 40 x
   40 `d_i` that are periodic in x and y, without piston, for 30/`Omega_ci`. They show
   whether the sheets tear by themselves while they wait for the shock. On Hortense they
   stayed quiet to the end: at most 0.10 `B0 d_e` reconnected, no islands. So `L = 1 d_i`
   in all shocks. (With `L = 10.0` `tilt60` would need 1160 rows, y from -116 to 116,
   because the sheets have to be 10 `L` apart.)
3. **`shock_csheet_tilt60.toml`**: the shock of `phaseC_s3_c5_window_th30_ly40.toml` in
   `shock_piston` (same plasma, output, ions followed and 30/`Omega_ci`), with sheets of
   `L = 1 d_i` and `n_cs = n0`, 20 `L` apart, without guide field, and with
   `compensate_stopped_ions`.
4. **`shock_csheet_tilt60_bg05.toml`**, the same with a guide field of 0.5 `B0`, and
   **`tilt30`** and **`tilt75`**.
5. **`shock_csheet_tilt60_clock90.toml`**: `tilt60` with [field and current turned by 90
   deg](#field-and-current-turned-about-the-normal-clock), so the same sheets without
   reconnection, and with a [reload region](#the-reload-region) of 8 `d_e` at `x_max`. The
   shock is perpendicular, `theta_Bn = 90`. Sheets of 1 `d_i` last for the up to
   30/`Omega_ci` that they wait for the shock ([test 8](#tests-of-the-tilted-sheets)).
   Keep the window of 200 `d_i`, although no field line leads ahead of a perpendicular
   shock: [ions run ahead of this one](#field-and-current-turned-about-the-normal-clock).
   After 30/`Omega_ci` the front is 80 `d_i` from the piston, and they are up to 83 `d_i`
   ahead of it.
6. **`shock_csheet_none_th90.toml`**: the same shock without sheets, to compare 5 with
   (not with `th30_ly40`): `B` along z, 120 x 20 `d_i`, everything else as in 5. Without
   sheets hardly an ion gets ahead of the front, so the 40 `d_i` that are left there at
   the end are enough. (`phaseC_s3_c5_window.toml` of `shock_piston` is this shock too,
   but for 20/`Omega_ci`, 10 `d_i` high and without ions followed by number.)

```bash
/path/to/build/src/entity.xc -input gpu_test_tilted.toml
python shock_csheet.py shock gpu_test_tilted --tform 1
python ../shock_piston/downstream_cut.py check gpu_test_tilted
grep "stopped ions" gpu_test_tilted/gpu_test_tilted.info | tail -n 1
```

What to expect of the GPU test, from two CPU runs:

| | on 3 CPU threads | on 4 ranks, other random numbers |
| --- | --- | --- |
| `shock`: particle number off by | 0 in 19 outputs | 0 in 40 outputs |
| Harris pairs at the start; that came in | 99,831; 144,636 | 99,731; 144,655 |
| last line "stopped ions" | 235,166 pairs left out (26%), 0 still to come | 239,384 pairs left out (26%), 1 still to come |
| `shock`: front averaged over y; mean over the rows [`v_p`] | 1.19; 1.25 | 1.18; 1.25 |
| `shock`: `n_i`, `abs(B)`, `T_i`, `T_e` behind it | 3.2; 1.6; 10.9; 2.7 | 3.2; 1.6; 11.0; 2.7 |
| `check`: residual of Gauss's law, and its largest change [`n_e0`] | 0.014; 5e-6 | 0.014; 6e-6 |
| `check`: `div B`, and its largest change [`B0/d_e`] | 0.032; 1e-4 | 0.033; 7e-5 |

The particle number has to be exact on a GPU too; the other values should be about the
same. `check` does not know the Harris pairs and gives their number (about 240,000) as
missing. Clearly fewer pairs left out would mean that ions were stopped but not counted.
Three CPU threads take 20 minutes for the 9428 steps, a GPU 2 if a step takes 12 ms.

| | `tilt60`, `tilt60_bg05`, `tilt60_clock90` | `tilt30` | `tilt75` | `none_th90` | at rest, `L = 1 d_i` | at rest, `L = 2 d_i` |
| --- | --- | --- | --- | --- | --- | --- |
| box [`d_i`] | 200 x 46 | 96 x 80 | 200 x 42 | 120 x 20 | 20 x 40 | 40 x 40 |
| cells, 5 per `d_e` | 5000 x 1152 | 2400 x 2000 | 5000 x 1040 | 3000 x 500 | 500 x 1000 | 1000 x 1008 |
| `D` [`d_e`]; `theta_Bn` [deg] | 99.8; 30 (with `Bg`: 39, with `clock`: 90) | 100.0; 60 | 100.5; 15 | –; 90 | 100.0; – | 100.8; – |
| sheets that the shock meets, at any `y` | 4-5 (with `clock`: 5-6) | 8 | 2-3 | – | – | – |
| the same shock without sheets (`shock_piston`) | `th30_ly40` (with `clock`: `none_th90`, here) | `th60` | `th15` | – | – | – |
| particles at the start; at the end | 4.1e8; 6.8e8 | 3.4e8; 8.1e8 | 3.7e8; 6.1e8 | 9.6e7; 2.0e8 | 3.5e7 | 7.7e7 |
| ions in the fullest rank at the end: 8 ranks; 32 ranks | 4.5e7; 1.2e7 | 5.4e7; 1.6e7 | 4.1e7; 1.1e7 | 1.4e7; 3.7e6 | 1.8e7 (1 rank) | 3.9e7 (1 rank) |
| LUMI, 8 GPUs | 4.6 h | 4.8 h | 4.1 h | 1.5 h | 2.4 h on 1, 0.9 h on 4 | 4.9 h on 1, 1.5 h on 4 |
| LUMI, GPU-hours billed | 18 | 19 | 16 | 6 | 1.2 to 1.7 | 2.5 to 3.0 |
| Hortense, 1 node, 32 ranks x 4 threads | 38 h | 45 h | 35 h | 11 h | 2.3 h | 5.0 h |
| Hortense, 2 nodes, 64 ranks x 4 threads | 23 h (47 node-hours) | 27 h (53) | 21 h (42) | – | – | – |
| the same without load balancing: LUMI; Hortense, 1 node | 9.8 h; 100 h | 9.3 h; 85 h | 8.9 h; 90 h | 2.1 h; 16.5 h | – | – |
| output [GB] | 63 | 52 | 57 | 17 | 3.5 | 7 |
| one checkpoint at the end [GB] | 37 | 44 | 33 | 11 | 1.9 | 4 |

- **Where the numbers come from.** The runs without sheets of `shock_piston`, scaled with
  the cells and with the 10% of plasma that the sheets add (`2 n_cs L / D`), and a model
  of the [load balancing](#load-balancing-and-sorting), which shares the particles out to
  within 4-9% on 8 ranks and 8-28% on 32. LUMI: 118,000 steps of 10 ms plus 1.8 ns per
  particle on the fullest rank, as [above](#a-lumi-sized-run), a fit to ranks of up to 3e7
  particles; these reach 1e8. Hortense: 63 ns per particle on the fullest rank, as in the
  run of test 3 with `L_y = 20 d_i` there (12.3 h on one node). Sorting may take another
  tenth off; that is not in these numbers.
- **On Hortense** take one node per shock, with 32 ranks of 4 threads in all, the fastest
  of the layouts tried there (16 x 8 takes 10% longer, 8 x 16 14%). One node is the
  cheapest and stays below the limit of 72 h; without load balancing none of the three
  shocks would. More ranks along x pay less and less, because ranks get no narrower than
  about 10 cells, and they need the [corrections in `src/`](#load-balancing-and-sorting),
  which Hortense does not have: without them most runs of `tilt30` and `none_th90` stop on
  64 ranks.
- **`maxnpart`** in the inputs is for 8 ranks without load balancing. With it, 7e7 is
  enough on 8 ranks. With 32 ranks use 2e7 (`tilt30`: 2.5e7, `none_th90`: 7e6), and with
  64 half of that: this takes 75 to 95 GB on a node (`none_th90`: 30), and the values
  scaled from 8 ranks (6e7) 220 GB.
- **On LUMI** load balancing and sorting have not been tested on a GPU. Run the GPU test a
  second time with the lines from [there](#load-balancing-and-sorting), and compare.
- **Comparing the tilts.** Use the table of `tearing` with the time since the front
  passed: the reconnected flux and the islands per sheet at the same age. Do not compare
  `max A - min A` of the whole box, or the sum over it: both grow with the length of sheet
  that the shock has met, which differs between the tilts.
- **Checkpoints.** The inputs set `max_shm_size = 2147483648` under `[adios2]`. Without
  it, checkpoints above 2 GiB per rank are damaged. Two are kept, and there are three
  while a new one is written.
- **Continuing a run** (`-continue`): entity starts a new `<name>.info`, so copy the old
  one first. The lines "Harris pairs", "stopped ions" and "reload region" begin again, and
  `shock` checks the particle number from there on.
- **Length.** In `tilt60` and `tilt75` ions run ahead of the shock along `B`, hence the
  200 `d_i` ([see above](#what-the-boundaries-do-to-tilted-sheets)); in `tilt60_clock90`
  from sheet to sheet. At `theta_Bn = 60` none do without sheets, hence the 96 `d_i` of
  `tilt30`. Its front should move at 1.41 `v_p`, as in the long run without sheets
  (`th60`); then `x_max` is 41 `d_i` ahead of it at the end. Sheets let some ions through
  there too. In a test at `tilt = 30` with sheets 5 `d_i` apart (to 3/`Omega_ci`), 99% of
  the ions ahead of the front are within 37 `d_e` of it, without sheets within 9. Test
  particles in the field of `tilt30`, whose sheets are 20 `d_i` apart: one ion in a
  thousand outruns the front for good, 99% of those ahead are within 10 to 22 `d_i` after
  30/`Omega_ci`, and 0.4% or less get as far as `x_max`. In the test the front is where it
  is without sheets up to 2/`Omega_ci`, and 10 `d_e` farther after 2.8/`Omega_ci`. The
  lines "stopped ions" in `<name>.info` show how many ions reach `x_max`.
- **`acceleration.py`** keeps all ions of a run in memory: about 20 GB for each of these.

```bash
python shock_csheet.py equilibrium csheet_equilibrium_tilt90      # 2. do the sheets hold?
python shock_csheet.py tearing csheet_equilibrium_tilt90
python shock_csheet.py shock shock_csheet_tilt60                  # 3. front, sheets, particle number
python shock_csheet.py tearing shock_csheet_tilt60                # islands ahead of the front and behind it
python shock_csheet.py crossing shock_csheet_tilt60 --control phaseC_s3_c5_window_th30_ly40
python ../shock_piston/acceleration.py shock_csheet_tilt60 phaseC_s3_c5_window_th30_ly40
python shock_csheet.py crossing shock_csheet_tilt60_clock90 --control shock_csheet_none_th90   # 5. and 6.
python ../shock_piston/acceleration.py shock_csheet_tilt60_clock90 shock_csheet_none_th90
```
