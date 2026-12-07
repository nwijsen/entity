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

## Build and run

```bash
cmake -B build -D pgen=shock_piston -D output=ON [-D mpi=ON -D Kokkos_ENABLE_HIP=ON -D Kokkos_ARCH_AMD_GFX90A=ON]
cmake --build build -j
cd runs/<name> && /path/to/build/src/entity.xc -input shock_piston.toml
```

On macOS, also pass `-D CMAKE_DISABLE_FIND_PACKAGE_Kokkos=ON
-D CMAKE_DISABLE_FIND_PACKAGE_adios2=ON` when the libraries are not installed.
Otherwise the repository's own `cmake/kokkosConfig.cmake` is picked up as
`KokkosConfig.cmake`, because the filesystem is case-insensitive.
