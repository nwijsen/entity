# shock_csheet: key figures

Figures from the tests described in [`../README.md`](../README.md), made with
`shock_csheet.py`. Physics throughout: `m_i/m_e = 25`, `beta_i = beta_e = 1`,
`omega_pe/Omega_ce = 10`, piston at 0.09 `c`, B along +-y (in the simulation
plane; one run of `tearing_guide.png` also has a guide field), sheet with `L = 1 d_i`
and `n_cs = n0` facing the shock; in `tilted_*.png` a pair of sheets at 45 deg to it, with
`L = 0.5 d_i`. In the last figures the sheets carry their current in the plane (`clock = 90`).

| Figure | Content |
|---|---|
| `equilibrium_1d.png` | Test 1: profiles of the sheet at the start, the middle and the end of 12/`Omega_ci` against the derived ones; its position, width, balance and temperatures against time |
| `shock_1d.png` | Test 2: x-t diagrams of the shock crossing the sheet, shock position against the run without a sheet, profiles, the null, the current around it and the compression on each side |
| `shock_1d_ions.png` | Test 2: ion phase space around the front before, during and after the crossing, with and without the sheet; the burst of ions that leaves through the null |
| `tearing_2d.png` | Test 3: maps of the ion density and of `J_z` around the null, with field lines, before, during and after the crossing; the flux function along the null line, its modes, and the reconnected flux against the same sheet without the shock (grey bands: the front is in the sheet) |
| `tearing_origin.png` | Test 3, what makes the sheet tear: reconnected flux against time. Left: the sheet swept up by the shock: test 3, the same with another random seed, with `T_y` set to `T_z` around the null from t = 1.9 or 3.2/`Omega_ci` on, and without a shock. Right: the squeezed sheet at rest, isotropic or hotter across B by the factors given. Horizontal line: 0.3 `B0 d_e`, the least flux that counts as an island. Made with `rest_flux.py` of the run folder |
| `tearing_guide.png` | Test 3 with a guide field of 0.5 `B0` against test 3. Left: reconnected flux (logarithmic; grey band: noise in the isotropic sheet at rest) and number of islands against time. Right: `J_z` around the null with field lines at t = 4.9/`Omega_ci`; dots: the islands counted on the left. Made with `guide_flux.py` of the run folder |
| `tilted_shock.png` | [Tilted sheets](../README.md#tests-of-the-tilted-sheets), test 4: ion density averaged over y against x and time, with the piston and the front; the front, and how uneven it is along y; the density at the end with the front in every row of cells; profiles across the sheets ahead of the front, as loaded and as they came in at `x_max`, against the derived ones |
| `tilted_tearing.png` | The same run: maps of the ion density and of `J_z` with field lines; the flux lost at the null line of each sheet against time and the place where its plasma was loaded (black line: the front); the reconnected flux of each sheet ahead of the front and behind it |
| `reload_region.png` | [The reload region](../README.md#the-reload-region), test 9: ion density and `E_x` at `tilt = 60`, `clock = 90` with `L = 0.5 d_i`, at t = 2.6/`Omega_ci`, without the region and with it; right of the dotted line plasma that came in through `x_max` |
| `at_rest_clock90.png` | [Test 8 of the tilted sheets](../README.md#tests-of-the-tilted-sheets): sheets at rest with their current in the plane, `L` = 0.5 and 1 `d_i`: half-width, null line, `T_e` and the fluctuations of `E` and `B` against time; dashed: twice the particles, dotted: current across the plane (`clock = 0`) |
