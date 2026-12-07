# `shock_piston`: piston-driven shock into a uniform plasma

A reflecting piston starts at `x_min` and moves to `+x` at `v_piston` into a
uniform, magnetised electron-ion plasma at rest. The compressed plasma ahead of
the piston moves with it, and a shock detaches and runs into the upstream at
about `v_piston * r / (r - 1)`, where `r` is the compression ratio.

This is the same shock as the reflecting-wall setup with inflow `v_in`, seen
from the upstream rest frame. Set `v_piston = v_in` (non-relativistic boost).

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
| `shock_piston_2d.toml` | 2D, 140 x 10 `d_i`, 15/`Omega_ci`, about 2e8 particles, MPI split along x |

In 2D, `Bphi = 0` puts B along z, out of the simulation plane, which compares
directly with 1D. `Bphi = 90` puts B in the plane, along y.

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
python $S $R shock                                  # x_shock(t), v_shock, r, M_A (table + plot)
python $S $R phase -t 500 -s 2 1 -p x ux            # phase space (x y ux uy uz E)
python $S $R spectra --xrange 60 90 -t 250 500 700  # E dN/dE in an x-window
```

- `--units ion` puts x in `d_i`, t in `1/Omega_ci`, velocities in `v_A` and
  temperatures in units of their initial value.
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
any waves that run ahead of the shock.

On macOS, also pass `-D CMAKE_DISABLE_FIND_PACKAGE_Kokkos=ON
-D CMAKE_DISABLE_FIND_PACKAGE_adios2=ON` when the libraries are not installed.
Otherwise the repository's own `cmake/kokkosConfig.cmake` is picked up as
`KokkosConfig.cmake`, because the filesystem is case-insensitive.
