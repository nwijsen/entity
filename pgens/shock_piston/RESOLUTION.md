# Step 2: How coarse can the grid be with higher-order shapes?

**Goal:** find the coarsest grid and the cheapest shape-and-filter combination
that gives the **same shock** as the current reference, without numerical
heating over a production-length run. The answer is stated as the largest
**Δx/λ_D** and **Δx/d_e** that pass, not as "cells per d_e at today's T_e",
so that it carries over to the regimes we want to reach (ω_pe/Ω_ce = 20,
m_i/m_e = 100, 3D).

**Payoff:** going from 10 to 3 cells per d_e in 2D means 11× fewer cells and
3.3× fewer time steps, i.e. **up to ~30×** fewer particle pushes at fixed ppc0.
Two things eat into that and are measured below: the higher per-particle cost
of Esirkepov S2/S3 (3×3 and 4×4 stencil points in 2D, against ~2×2 for
zigzag), and any increase in ppc0 needed to keep the noise down.

## Starting point

At β_e = 1, T_e = 1 / (2 (ω_pe/Ω_ce)²), so λ_D/d_e = √T_e halves when
ω_pe/Ω_ce doubles. The target regime is therefore twice as hard as the current
one at the same number of cells per d_e:

| cells per d_e | Δx/d_e | Δx/λ_D at ω_pe/Ω_ce = 10 (T_e = 0.005) | Δx/λ_D at ω_pe/Ω_ce = 20 (T_e = 0.00125) |
|---|---|---|---|
| 10 (now) | 0.1 | 1.4 | 2.8 |
| 5 | 0.2 | 2.8 | 5.7 |
| 3 | 0.33 | 4.7 | 9.4 |
| 2 | 0.5 | 7.1 | 14.1 |

At fixed β the gyroradii stay fixed in units of d_e: r_ce = 0.71 d_e and
r_ci = 3.5 d_e (m_i/m_e = 25), whatever ω_pe/Ω_ce is.

**Filters.** N passes of the 1-2-1 current filter smooth over σ ≈ √(N/2)·Δx.
The same pass count is much stronger on a coarse grid, and a quiet-plasma test
rewards smoothing by construction (less noise, less heating). So the number of
passes is not a free setting; it is capped by a physical width,
**σ ≤ 0.5 d_e**:

| cells per d_e | passes allowed (σ ≤ 0.5 d_e) | σ for 4 passes | current kept at k·d_e = 1 / 2 with 4 passes |
|---|---|---|---|
| 10 | any (≤ 50) | 0.14 d_e | 0.99 / 0.96 |
| 5 | ≤ 12 | 0.28 d_e | 0.96 / 0.85 |
| 3 | ≤ 4 | 0.47 d_e | 0.89 / 0.64 |
| 2 | ≤ 2 | 0.71 d_e | 0.78 / 0.35 |

The point of higher-order shapes is that they should need *fewer* passes than
zigzag, so S2/S3 are tested with 2-4 passes. 8 passes is included once, at
3 cells per d_e, only to show what over-filtering hides.

**What counts as "the same":** within ~1 d_e of the reference in shock
position; within a few % to ~10% in compression, temperatures and electron
spectrum; no upstream heating. "Within 3%" is only meaningful against the
run-to-run scatter of the reference itself, which is measured in phase B.

---

## Phase A: numerical heating without a shock (laptop, 1D; then a small 2D)

**Question:** which combinations keep a plasma at rest quiet for
20 Ω_ci⁻¹, as a function of Δx/d_e and Δx/λ_D?

- **Setup:** the `shock_piston` pgen with `setup.piston = false` (no piston)
  and periodic boundaries in every direction: a uniform
  plasma at rest with the same B₀ (θ_Bn = 90°, B along z), and no walls or
  MATCH layer to contaminate the measurement.
- **Same particle count in every 1D run:** 1000 cells and ppc0 = 128; the box
  length is 1000 / (cells per d_e) d_e (100 to 500 d_e, all ≫ r_ci). This
  keeps the statistics of the T and tail measurements the same everywhere.
- **Runtime:** 20 Ω_ci⁻¹ in each regime: 5000, 7071 and 10000 ω_pe⁻¹ for
  ω_pe/Ω_ce = 10, 14.1 and 20.
- **Builds:** zigzag (existing), Esirkepov S2 and S3
  (`-D deposit=esirkepov -D shape_order=2|3`). The field interpolation to the
  particles uses the same order as the deposit. S2 keeps N_GHOSTS = 2; S3
  needs 3.
- **Two axes, separated:** Δx/d_e (cells per d_e = 10, 5, 3, 2) and Δx/λ_D
  (ω_pe/Ω_ce = 10, 14.1, 20 at β = 1, i.e. T_e = 0.005, 0.0025, 0.00125). The
  ω_pe/Ω_ce = 20 runs are the exact target upstream.

| scheme | 10 cells/d_e | 5 | 3 | 2 |
|---|---|---|---|---|
| Zigzag + 4F (reference) | 10, 20 | 10, 14, 20 | 10, 14, 20 | 10, 14, 20 |
| S2 + 2F | 10, 20 | 10, 14, 20 | 10, 14, 20 | 10, 14, 20 |
| S2 + 4F | 10, 20 | 10, 14, 20 | 10, 14, 20 | 10, 14, 20 |
| S3 + 2F | 10, 20 | 10, 14, 20 | 10, 14, 20 | 10, 14, 20 |
| S3 + 4F | 10, 20 | 10, 14, 20 | 10, 14, 20 | 10, 14, 20 |
| S2 + 8F (over the cap) | | | 10, 20 | |

(entries: ω_pe/Ω_ce values run)

- **Noise check:** the runs that heat at 3 cells per d_e and
  ω_pe/Ω_ce = 20 (zigzag + 4F, S2 + 2F) are rerun with ppc0 scaled up 3.3× to
  keep the particles per d_e of the 10-cell run. If the fixed-ppc0 run heats
  and the scaled one doesn't, the heating is particle noise rather than grid
  heating, and the cost gain shrinks accordingly.
- **Diagnostics** (from the stats output, every 0.1 Ω_ci⁻¹, and spectra):
  - T_e and T_i per direction: x and y (⊥ B, mixed by gyration) and z (∥ B);
    1D grid heating need not be isotropic;
  - fluctuation energy ⟨E²⟩;
  - electron tail: fraction above 8 T_e compared with a Maxwellian at the
    measured temperature.
- **Pass:** T_e and T_i rise by < 5% over 20 Ω_ci⁻¹, and no tail above the
  Maxwellian beyond counting noise.
- **Then 2D:** the 2-3 best combinations plus the reference, in periodic
  128 × 128-cell boxes with ppc0 = 64, at ω_pe/Ω_ce = 20 (the harder case) for
  5 Ω_ci⁻¹, with B out of the plane (`Bphi = 0`) and in the plane
  (`Bphi = 90`). Heating behaves differently in 2D, and with B in the plane
  electrons stream along B inside the simulation plane. On the laptop this
  takes ~3 h for 8 runs.

**Result of phase A:** the shortlist of (Δx/d_e, Δx/λ_D, scheme) that
survive.

---

## Phase B: the shock itself (laptop, 1D) — a screen for gross failures

**Question:** does each survivor reproduce the shock, not just a quiet
upstream?

A 1D θ_Bn = 90° shock is set by ion reflection on the d_i scale and will look
right at almost any resolution that resolves d_e. The electron-scale physics
that coarse grids and filters damage (foot instabilities, front ripple,
electron heating) needs 2D. So phase B rules out gross failures and passes
**2-3 candidates** to phase C, not a single winner.

- **Reference:** 10 cells per d_e with zigzag + 4F, plus one convergence
  check of the reference itself (10 cells per d_e with S2 + 4F).
- **Noise floor:** a second realisation of the reference. The random seed is
  not an input (fixed constant plus domain index), so ppc0 is changed slightly
  (128 → 130). All criteria below are judged against max(criterion, 2 × the
  difference between the two references).
- **Runs:** each survivor at ω_pe/Ω_ce = 10 and 20, plus zigzag + 4F at
  3 cells per d_e as a negative control (`shock_compare.py inputs`; same
  formulas as `params.py`, CFL and the physics fixed). Fixed box of 90 d_i,
  10 Ω_ci⁻¹, ppc0 = 128.
- **Compare** shock-frame averages over t = 3-10 Ω_ci⁻¹, not snapshots.

| Metric | Pass |
|---|---|
| x_shock(t) and v_shock | within 1 d_e / 2% |
| Compression n_d/n_u and B_d/B₀ | within 3% (or the noise floor) |
| Downstream T_i and T_e (all downstream, and 2-8 d_i behind the shock) | within 10% |
| Reformation: overshoot mean and oscillation amplitude | within 15% |
| Reformation: overshoot history B_max(t) | rms difference < 0.5 × oscillation amplitude (ε < 0.5) |
| Reflected-ion column and foot width | within 20% |
| Upstream T_e 30-60 d_e ahead of the shock | no drift (< 5%) |
| Downstream electron spectrum | no excess above 25 T₀ (> 20%) |

The plan asked for the reformation *period*. The shock history turned out to
be deterministic: all runs follow the same x_shock(t) and B_max(t) from the
same initial state, with overshoot peaks every ~2 Ω_ci⁻¹ and a ~4 Ω_ci⁻¹
breathing of the shock position, too slow for a period fit over 7 Ω_ci⁻¹. So
the histories are compared directly (ε) instead.

**Result of phase B:** 2-3 candidates for 2D, or the honest answer that the
shock needs more resolution than the bulk plasma does.

---

## Phase C: decision in 2D, and cost (LUMI)

- **Runs:** the reference and the 2-3 candidates in 2D, with the same ppc0
  (64) for all, for ≥ 8 Ω_ci⁻¹ (the test-B input, 2 Ω_ci⁻¹ at ppc0 = 16, is
  too short for the shock to form and too noisy for spectra). Both
  `Bphi = 0` and `Bphi = 90`. From phase B: S3 + 2F at 5 cells/d_e (first
  choice), S2 + 4F at 5 cells/d_e, and S3 + 2F at 3 cells/d_e (aggressive).
  The reference at ω_pe/Ω_ce = 20 is S2 + 4F at 10 cells/d_e (zigzag has an
  electron tail there).
- **Particle noise:** phase B showed that the reformation history and the
  downstream T_e depend on particles per d_e. At ppc0 = 64 in 2D the 5-cell
  runs have 1/4 of the particles per d_e² of the 10-cell runs, so rerun the
  first choice with 4× ppc0 once, and the 10-cell reference with 4× ppc0 to
  pin down the converged electron heating.
- **Compare** the phase B metrics plus the ripple of the front and the
  downstream electron spectrum.
- **Cost:** time per step and per particle for each scheme, to turn "up to
  ~30×" into the real gain.
- **Moving window with S2/S3** (the step-3 overlap): done. entity drops
  current deposited behind a CONDUCTOR wall, and its filter mirrors the first
  cells there; S2/S3 deposit up to 2 cells behind a particle. The window now
  trails the piston by `setup.window_lag` cells (default
  N_GHOSTS + 1 + current_filters, 6 for S3 + 2F). The 1D S3 + 2F test at
  5 cells/d_e (README, "Moving window") checks Gauss's law at the piston
  (round-off with the lag; with the old lag 0 it failed at the two wall nodes
  by up to 1e-2 n_e0), particle conservation (exact), the seam at x_max
  (clean) and the shock against the phase B fixed box (position and ion-scale
  state within the noise of two fixed-box realisations). The first refresh at
  x_max (whole MATCH layer re-drawn at every shift) heated the downstream
  electrons late in the run (+3.5% at 9.5 Ω_ci⁻¹). With the current one (a
  band at the inner edge of the layer, and E_x no longer damped) the
  downstream T_e stays within +0.9% of the fixed box, the electron tail
  within +3% and the upstream within 0.3%. In 1D phase C can use either box.
  In 2D (README, "Test in 2D": S3 + 2F at 5 cells/d_e, ppc0 = 32, Bphi = 0,
  45 d_i window against a 90 d_i fixed box), the MATCH layer absorbs at x_max
  with E_x and the part of E_y that varies along y undamped (in 2D these hold
  the plasma's own field; the layer damps only the y-mean of E_y): no field
  component piles up in front of it or builds up in time. The shock matches
  the fixed box (position within 0.19 d_e, ion-scale metrics within 1.4%),
  and the downstream T_e within 0.4% while the shock is in plasma that
  started in the box. In plasma that came in through x_max, a layer that
  damped all of E_y left a frozen background charge (3 times the upstream
  charge fluctuation) and made the electrons behind the shock 1.5-3.3% hotter
  than in the fixed box. With only the y-mean damped, the charge is down to
  what the x_max edge leaves (0.6, as in 1D), and the excess to +0.9 to
  +1.6% near the shock (+0.6% over the whole downstream at 10 Ω_ci⁻¹), which
  one realisation per box cannot separate from noise. Phase C can use a
  window in 2D where ~1-2% in the late downstream T_e is acceptable;
  otherwise the fixed box.

---

## Phase A results

Inputs, runner and analysis: `heating.py` (see its docstring). Runs on the
laptop (M1 Pro, single precision, Kokkos Threads). Full tables, including
ω_pe/Ω_ce = 14.1: `runs/phaseA/1d/summary.md`; figures:
`runs/phaseA/1d/heating_Te.png`, `heating_summary.png`.

### 1D (1000 cells, ppc0 = 128, 20 Ω_ci⁻¹)

ΔT_e over the run in %, and in brackets the fitted heating rate in % per
1000 ω_pe⁻¹ (fit over the last 80% of the run). The rate is the number that
carries over to other run lengths. The small negative ΔT (−0.2 to −0.5%) of
quiet runs is the initial build-up of thermal field fluctuations (T_∥ drops by
the same amount), not cooling.

**Target regime, ω_pe/Ω_ce = 20 (T_e = 0.00125):**

| scheme | 10 cells/d_e (2.8 λ_D) | 5 (5.7 λ_D) | 3 (9.4 λ_D) | 2 (14.1 λ_D) |
|---|---|---|---|---|
| zigzag + 4F | +3.9 (0.44) | +14.3 (1.50) | +29.2 (3.04) | +48.8 (5.31) |
| S2 + 2F | | +0.5 (0.10) | +2.5 (0.31) | +4.3 (0.51) |
| S2 + 4F | −0.2 (0.00) | +0.1 (0.06) | +0.4 (0.10) | +1.0 (0.15) |
| S2 + 8F | | | −0.3 (0.01) | |
| S3 + 2F | | −0.3 (0.02) | −0.3 (0.01) | −0.3 (0.03) |
| S3 + 4F | | −0.3 (−0.01) | −0.3 (0.02) | −0.5 (0.00) |

**Current regime, ω_pe/Ω_ce = 10 (T_e = 0.005):**

| scheme | 10 cells/d_e (1.4 λ_D) | 5 (2.8 λ_D) | 3 (4.7 λ_D) | 2 (7.1 λ_D) |
|---|---|---|---|---|
| zigzag + 4F | +0.2 (0.11) | +1.8 (0.43) | +5.0 (1.12) | +10.1 (2.24) |
| S2 + 2F | | −0.2 (0.05) | −0.2 (0.06) | +0.4 (0.19) |
| S2 + 4F | −0.1 (0.03) | −0.2 (0.00) | −0.1 (0.06) | −0.2 (0.06) |
| S2 + 8F | | | −0.3 (0.00) | |
| S3 + 2F | | −0.4 (0.02) | −0.4 (−0.01) | −0.4 (0.01) |
| S3 + 4F | | −0.3 (0.00) | −0.4 (0.01) | −0.4 (0.00) |

**Findings:**

1. **λ_D sets the zigzag heating.** At the same Δx/λ_D the heating rate is
   nearly the same whatever ω_pe/Ω_ce; all zigzag points follow
   rate ≈ 0.08 (Δx/λ_D)^1.7 % per 1000 ω_pe⁻¹ (ppc0 = 128; within 20% for all
   11 runs). The target regime
   is worse at the same cells per d_e because λ_D is half as large, and because
   20 Ω_ci⁻¹ is twice as many plasma periods.
2. **The heating is entirely perpendicular to B.** T_e⊥ rises, T_e∥ stays flat,
   and T_i barely moves (+1.9% at most). Heated zigzag runs grow an electron
   tail 1.4-2× above a bi-Maxwellian with the same T_⊥ and T_∥; the quiet runs
   stay at 0.8-1.3 (±12% counting noise on ~70 particles above 8 T_e).
3. **The current production setup is fine now but not at the target.** Zigzag
   at 10 cells/d_e heats at 0.11 % per 1000 ω_pe⁻¹ at ω_pe/Ω_ce = 10, but at
   0.44 at ω_pe/Ω_ce = 20: +3.9% over 20 Ω_ci⁻¹ at m_i/m_e = 25, and ~+18%
   over 20 Ω_ci⁻¹ (40000 ω_pe⁻¹) at m_i/m_e = 100.
4. **S3 needs only the lightest filter.** S3 + 2F stays at ≤ 0.03 % per
   1000 ω_pe⁻¹ (within the measurement scatter) down to 2 cells/d_e
   (14 λ_D), 15× quieter than today's zigzag at 10 cells/d_e. S2 needs 4 passes
   beyond ~5 λ_D; with 2 passes it heats at 9-14 λ_D (0.31-0.51).
5. **The residual heating is particle noise.** Raising ppc0 3.3× (same
   particles per d_e as the 10-cell runs) cuts the rate at 3 cells/d_e,
   ω_pe/Ω_ce = 20 from 3.04 to 0.78 for zigzag and from 0.31 to 0.09 for
   S2 + 2F, i.e. roughly ∝ 1/ppc0. Higher-order shapes and filtering suppress
   this noise; more particles do too, but at full cost, and not enough for
   zigzag: with 3.3× the particles it still heats +7.4% (tail 2× above a
   bi-Maxwellian), and at the same particles per d_e it heats 1.8× faster than
   at 10 cells/d_e.

**Heating budget** (5% over 20 Ω_ci⁻¹ ⇒ maximum rate):

| regime | 20 Ω_ci⁻¹ in ω_pe⁻¹ | max rate | passes at ≤ 3 cells/d_e (1D) |
|---|---|---|---|
| ω_pe/Ω_ce = 10, m_i/m_e = 25 | 5000 | 1.0 | S2 + 2F/4F, S3, (zigzag fails at 3) |
| ω_pe/Ω_ce = 20, m_i/m_e = 25 | 10000 | 0.5 | S2 + 4F, S3, (S2 + 2F marginal at 2) |
| ω_pe/Ω_ce = 20, m_i/m_e = 100 | 40000 | 0.125 | S3 + 2F/4F, S2 + 4F at 3 only |

**Cost (laptop CPU, per step at equal particle number):** S2 ≈ 1.3× and
S3 ≈ 1.6× zigzag in 2D (1.2× and 1.35× in 1D). GPU numbers come from
phase C.

**1D shortlist** (passing, with σ ≤ 0.5 d_e): **S3 + 2F at 3 and
2 cells/d_e** (σ = 0.33 and 0.50 d_e), **S2 + 4F at 3 cells/d_e**
(σ = 0.47 d_e). S3 + 4F at 3 cells/d_e also passes but has no advantage over
S3 + 2F; S2 + 4F and S3 + 4F at 2 cells/d_e exceed the filter cap.

### 2D (128 × 128 cells, ppc0 = 64, ω_pe/Ω_ce = 20, 5 Ω_ci⁻¹)

Periodic square boxes (42.7 d_e at 3 cells/d_e), the 1D shortlist plus
zigzag at 10 and 3 cells/d_e, B out of the plane (`Bphi = 0`, B along z) and
in the plane (`Bphi = 90`, B along y). Shorter runs than in 1D, so the rate is
the number to compare; it is steady over the run (the fits over the last 80%
and the last 50% agree to ±0.02). Tables and figures: `runs/phaseA/2d/`.

| run | Δx/λ_D | σ [d_e] | rate (% per 1000 ω_pe⁻¹), B out of plane | B in plane | tail / bi-Maxw. |
|---|---|---|---|---|---|
| zigzag + 4F, 10 cells/d_e | 2.8 | 0.14 | 0.27 | | 1.13 |
| zigzag + 4F, 3 cells/d_e | 9.4 | 0.47 | 2.22 | | 1.97 |
| S2 + 4F, 3 cells/d_e | 9.4 | 0.47 | 0.08 | 0.07 | 1.00 / 1.00 |
| S3 + 2F, 3 cells/d_e | 9.4 | 0.33 | 0.06 | 0.08 | 1.04 / 0.98 |
| S3 + 2F, 2 cells/d_e | 14.1 | 0.50 | 0.10 | 0.08 | 1.02 / 0.95 |

(tails: ~570 particles expected above 8 T_e, so ±4% counting noise)

- **2D confirms 1D.** The ranking and the size of the effect are the same:
  zigzag at 3 cells/d_e heats 2.2 % per 1000 ω_pe⁻¹ (tail 2× a
  bi-Maxwellian); the shortlist stays 3-4× below today's zigzag at
  10 cells/d_e, with exactly Maxwellian tails.
- **B in the plane changes nothing** for the plasma at rest (rates within
  ±0.02). Electron-scale physics along B still has to be tested with the shock
  itself (phases B and C).
- **The 2D floor is ~0.07** for all three shortlist entries, against 0.01-0.03
  in 1D, consistent with half the particles per cell (64 vs 128) in a
  second dimension. At that rate the target run (ω_pe/Ω_ce = 20,
  m_i/m_e = 100, 40000 ω_pe⁻¹) heats ~3%; today's zigzag at 10 cells/d_e
  (0.27) would heat ~11%.

### Phase A conclusion

- **Shortlist for phase B:** S3 + 2F at 3 cells/d_e (first choice: quietest
  with the lightest filter, σ = 0.33 d_e), S2 + 4F at 3 cells/d_e (cheaper per
  step, σ = 0.47 d_e), and S3 + 2F at 2 cells/d_e (the most aggressive option,
  σ = 0.50 d_e, Δx = 0.5 d_e = 0.7 r_ce: watch whether the shock tolerates it).
- **In units that carry over:** with S3 + 2F a plasma at rest stays quiet up to
  at least Δx = 14 λ_D and Δx = 0.5 d_e; S2 + 4F up to 9.4 λ_D and 0.33 d_e
  (it starts to drift at 14 λ_D in 1D, 0.15).
- **Zigzag is out** below 10 cells/d_e, and marginal even at 10 cells/d_e for
  ω_pe/Ω_ce = 20 runs longer than ~10⁴ ω_pe⁻¹.
- **Cost of the change** (laptop CPU, per particle-step): S2 ≈ 1.3×,
  S3 ≈ 1.6× zigzag. At 3 cells/d_e, S3 + 2F in 2D needs ~1/23 of the
  particle-steps × cost of today's 10-cell zigzag run at the same ppc0
  (11× fewer cells, 3.3× fewer steps, 1.6× cost per step).
- **Not tested here:** whether the shock (reflected ions, foot, electron
  heating) is reproduced at these resolutions — that is phase B and C.

---

## Phase B results

Inputs, runner and analysis: `shock_compare.py` (see its docstring). 1D,
m_i/m_e = 25, β = 1, θ_Bn = 90°, M_A = 4.5 in the piston frame (v_shock ≈ 7 v_A
in the upstream frame), fixed box of 90 d_i, 10 Ω_ci⁻¹, ppc0 = 128 unless noted.
Averages over t = 3-10 Ω_ci⁻¹. Full tables: `runs/phaseB/summary.md`; figure:
`runs/phaseB/shock_compare.png`. 23 runs, plus a second realisation of
S3 + 2F at 5 cells/d_e for the window test (below). The running means of the
analysis are centred; an earlier version shifted x_shock by half a cell at 10
and 2 cells/d_e, which moved the numbers below by a few tenths of a percent
(the reflected-ion column at 2 cells/d_e by up to 10 points) and changed no
verdict.

**References.** At ω_pe/Ω_ce = 10, zigzag and S2 + 4F at 10 cells/d_e agree to
≤ 0.4% in every bulk quantity, and the second realisation (ppc0 = 130) to
≤ 0.4% (1-5% for the reformation amplitude, foot width and tail). At
ω_pe/Ω_ce = 20, 10-cell zigzag carries a 20% larger electron tail above 25 T₀
and +1.7% T_e near the shock (its noise heating, see phase A), so **S2 + 4F at
10 cells/d_e is the reference** below.

**Deviation from S2 + 4F at 10 cells/d_e** (%, ω_pe/Ω_ce = 10 / 20; "near" = 2-8
d_i behind the shock, "all" = whole downstream including the plasma shocked
during formation; ε = overshoot-history mismatch, pass < 0.5):

| run (cells/d_e, ppc0) | ion-scale (v_sh, n_d, B_d, T_i, overshoot) | T_e,d near | T_e,d all | reform. amplitude | ε | e⁻ tail > 25 T₀ | verdict |
|---|---|---|---|---|---|---|---|
| S3 + 2F, 5, 128 | ≤ 0.9 | −0.6 / −0.9 | +0.1 / −0.4 | +0.6 / −2.6 | 0.33 / 0.39 | +11 / +17 | pass |
| S3 + 2F, 5, 256 | ≤ 2.3 | −2.8 / −5.1 | −5.0 / −8.4 | +4.9 / +0.1 | 0.28 / 0.25 | −7 / −18 | pass |
| S2 + 4F, 5, 128 | ≤ 1.1 | −1.7 / −3.0 | −2.6 / −5.0 | −0.2 / −3.4 | 0.29 / 0.35 | +8 / −0 | pass |
| S3 + 8F, 5, 128 | ≤ 2.2 | – / −6.5 | – / **−10.5** | – / −5.6 | – / 0.37 | – / −19 | fail (T_e, see 5.) |
| S3 + 2F, 3, 128 | ≤ 0.6 | −1.9 / −3.5 | −2.7 / −5.6 | **+15.5** / +13.5 | **0.71 / 0.69** | +1 / +14 | fail (noise) |
| S3 + 2F, 3, 427 | ≤ 3.9 | −4.5 / −7.8 | −8.1 / **−13.4** | −2.1 / −5.5 | 0.08 / 0.15 | −22 / −29 | marginal |
| S2 + 4F, 3, 128 | ≤ 1.7 | −3.0 / −4.9 | −5.0 / −8.5 | **+17.3** / +8.7 | **0.72 / 0.76** | −21 / −10 | fail (noise) |
| S3 + 2F, 2, 128 | ≤ 1.8 | −3.9 / −6.4 | −5.8 / −9.9 | **+17.8 / +17.9** | **0.78 / 0.74** | −17 / −11 | fail |
| zigzag + 4F, 3, 128 | ≤ 1.0 | −1.2 / +6.8 | −3.6 / +2.7 | **+17.0** / +8.8 | **0.73 / 0.66** | **+30 / +136** | fail (tail; upstream +5% at 20) |

(ppc0 = 256 at 5 cells/d_e and 427 at 3 cells/d_e give the same particles per
d_e as ppc0 = 128 at 10 cells/d_e. S3 + 8F was run at ω_pe/Ω_ce = 20 only.)

**Findings:**

1. **The ion-scale shock is reproduced at every resolution tested.** Shock
   speed, compression, B_d, downstream T_i and the mean overshoot agree to
   ≤ 1% in all runs at ppc0 = 128 (≤ 4% at higher ppc0), the shock position to
   0.3-0.75 d_e, the reflected-ion column to ±9% and the foot width to ±12%.
   Even zigzag at 3 cells/d_e gets these right: 1D does not discriminate here,
   as expected.
2. **The reformation history is sensitive to particle noise, not to the
   grid.** At ppc0 = 128 every 3- and 2-cell run (any scheme) has a 9-18%
   larger overshoot oscillation and a different overshoot history (ε ≈ 0.7,
   against 0.1 between the 10-cell runs). With the same particles per d_e as
   the reference (ppc0 = 427 at 3 cells/d_e) the history matches again
   (ε = 0.08-0.15) and the amplitude is within 6%. At 5 cells/d_e, ppc0 = 128
   already suffices (ε ≤ 0.39). Two realisations of S3 + 2F at 5 cells/d_e
   (ppc0 = 128 and 130, ω_pe/Ω_ce = 20) differ by ε = 0.30 and 4% in the
   reformation amplitude (0.11 and 3.5% for the 10-cell pair): at this
   resolution, realisation noise alone takes ε to 0.3 of the 0.5 limit.
3. **Downstream electron heating is the resolution-limited quantity.** At
   fixed particles per d_e, T_e behind the shock falls with the cell size:
   −3 / −5% at 5 cells/d_e and −5 / −8% at 3 cells/d_e (near the shock);
   larger (−5 to −13%) for the whole downstream, whose oldest plasma was
   shocked during formation. At ppc0 = 128 the extra noise heating of the
   coarse runs hides about half of this deficit. Part of the reference's own
   T_e may be noise heating too (T_e falls when particles per cell grow at
   fixed grid); a 10-cell run with 4× ppc0 would pin down the converged value
   (not run).
4. **No S2/S3 run grows an extra electron tail**; zigzag at 3 cells/d_e does
   (+30% at ω_pe/Ω_ce = 10, +136% at 20) and heats its upstream by 5% at 20:
   the negative control fails as it should.
5. **More filtering removes noise heating, not the resolution deficit.**
   S3 + 8F at 5 cells/d_e (σ = 0.4 d_e, ω_pe/Ω_ce = 20 only) leaves the
   ion-scale shock unchanged (≤ 2.2%) and the overshoot history as it was with
   2 passes (ε = 0.37 against 0.39), but T_e behind the shock drops to −6.5%
   near the shock and −10.5% for the whole downstream (a fail), against
   −0.9% / −0.4% with 2 passes at the same ppc0. Doubling the particles
   instead (S3 + 2F at ppc0 = 256) gives nearly the same electrons (−5.1% /
   −8.4%, tail −18% against −19%), so the extra passes mostly remove the noise
   heating that props up T_e at ppc0 = 128. The 1.5-2 points they take beyond
   that may be real electron-scale heating smoothed away. They do not calm the
   reformation either (doubling ppc0 does: ε = 0.25). 2 passes stay.

**Verdict and phase C candidates:**

- **S3 + 2F at 5 cells/d_e** (first choice): passes every criterion at both
  ω_pe/Ω_ce, at ppc0 = 128 and 256; electrons within 1-5% near the shock.
  2D cost ≈ 1/5 of today's 10-cell zigzag run at the same ppc0 (4× fewer
  cells, 2× fewer steps, 1.6× per step).
- **S2 + 4F at 5 cells/d_e**: passes (electrons 2-5% low); ≈ 1/6 of today's
  cost.
- **S3 + 2F at 3 cells/d_e** (aggressive): ion-scale shock exact, but the
  downstream electrons are 5-8% (near) to 8-13% (all) cooler at equal noise,
  and the reformation history needs ~3× ppc0 in 1D. With that ppc0 the cost
  advantage over 5 cells/d_e is gone (1D: 0.40 vs 0.34 of the 10-cell cost),
  so 3 cells/d_e only pays off if a ~10% error in electron heating is
  acceptable and 2D turns out less noise-sensitive.
- **Dropped:** S3 + 2F at 2 cells/d_e (reformation amplitude +18%, foot −9
  to −12%, electrons up to −10%), zigzag below 10 cells/d_e, and 8 filter
  passes (finding 5).

So the answer to "how coarse?" is **5 cells per d_e with S3 + 2F** for runs
that care about electron heating, and 3 cells per d_e only for ion-scale
questions. The bulk plasma alone (phase A) would have allowed 2-3 cells/d_e:
the shock needs more resolution than the bulk plasma does.
