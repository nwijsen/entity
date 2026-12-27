#!/usr/bin/env python3
"""
Runs with a cut downstream (setup.downstream_length, 1D and 2D): checks and comparison.

    python downstream_cut.py check RUN [RUN ...]
    python downstream_cut.py compare FULL RUN [RUN ...] [--twin FULL2] [--out DIR]

A RUN is the output folder of a run (with fields/, particles/ and <name>.info).

check: for every output with all particles of both species (stride 1, particle
and field output at the same steps, fields not downsampled; in 2D also
output.debug.as_is = true, the fields where they are on the grid):
- Gauss's law: residual R = (div E - K F^N rho) / (K n_e0) on the nodes up to
  5 d_e below the MATCH layer, with rho deposited with the particle shape, F^N
  the current filter and K from the run's parameters. R never changes at a fixed
  place, so what counts is its change from output to output, in particular within
  5 d_e of the wall. (R itself is not zero where slabs of the moving window came
  in, see README.md.)
- div B in 2D [B_0 / d_e], in the same way (without the cells at x_min, where the
  CONDUCTOR boundary sets B_x = 0).
- Particle number: what the box has swept up, minus what the cuts removed and the
  pairs left out for stopped ions (setup.compensate_stopped_ions).
- No plasma behind the wall.
- Fields at the wall, once there has been a cut: B_t behind it over B_t in the
  first d_e ahead of it (1: the magnetic pressure is balanced), and E_t behind it
  over v_wall x B_t, in 2D row by row.

compare: the runs with cuts against FULL, the same run without cuts in a box that
is long enough for the whole downstream, at the output times that all runs have
(set output.interval, in steps: with interval_time a restarted run writes at other
times). On one thread and in the same box the runs are identical until the first
cut.
TWIN, FULL with other random numbers (setup.seed), gives the noise floor: what a
difference in the particle noise alone does. Every run needs ions with
n_payloads_real = 1 (time of the last reflection off the wall) and tracking =
true, which makes the output follow the same ions for any stride, and fields that
are not downsampled. In 2D all fields are averaged over y first.
- When the wall can first act on the front: when a fast wave from the first cut
  gets there. The averages for the shock and the ions start then (at the first
  cut if the run ends less than 2 / Omega_ci later).
- Shock: speed (linear fit of the front, the rightmost x with n_i > 2 n_0),
  n_i, |B|, T_i and T_e 2-8 d_i behind the front (so keep at least 8 d_i),
  overshoot (max |B| within -2 to +1 d_i of the front) and its amplitude in time
  (reformation).
- Waves: |B| against FULL at the same time and distance from the front, averaged
  over 1 d_i (black line in the maps: the wall; white: not compared).
  Between the first and the second cut this is what one cut sends out (before it
  the runs are identical); later, in the first d_i ahead of the wall and 2-8 d_i
  behind the front, what the wall and its cuts change altogether. The cause: the
  wall holds plasma at v_p that moves faster or slower than that in FULL.
- Plasma in the first d_i ahead of the wall: n_i, T_i and T_e against FULL.
- Ions within 5 d_i of the front: energies in the rest frame of the piston, in
  units of the energy E_p of an ion at the piston speed.
- Ions that have hit the wall (as seen in the ion output): how many, how close to
  the front they come, and how many of the energetic ions near the front they are.
  For comparison the ions of FULL that have been as far behind the front as that
  wall.
"""

import argparse
import glob
import hashlib
import inspect
import os
import pickle
import re
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from functools import reduce

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import shock_compare as sc  # noqa: E402
from window_check import PAD, Window, as_yx, binomial, binomial2d, deposit, deposit2d, pairs_left_out, read_exact  # noqa: E402

CUT_LINE = re.compile(r"downstream cut at t = ([\d.]+): wall from x = (-?[\d.]+) to (-?[\d.]+), front at (-?[\d.]+), "
                      r"removed (\d+) electrons and (\d+) ions(?: \((\d+))?")
E_BINS = np.geomspace(0.05, 50.0, 61)  # ion energy [E_p]
E_MIN = (3.0, 6.0)  # [E_p] thresholds for the number of energetic ions
NEAR = 5.0  # [d_i] ions within this distance of the front count for the spectrum
XI = np.arange(-600, 1) * 0.1  # [d_i] distances from the front for the comparison of the downstream


def open_run(d):
    """The run with the output folder d, and its parameters (code units)."""
    run = sc.open_run(d)
    nx, ny = (list(np.ravel(run.attrs["grid.resolution"]).astype(int)) + [1])[:2]
    return run, dict(di=run.di, wci=run.wci, vA=run.vA, vp=run.vp, T0=run.temp, ratio=run.temp_ratio, Bmag=run.bmag,
                     mime=run.mime, nx=nx, ny=ny, dx=(run.x1_0 - run.x0) / nx,
                     ppc=float(run.a("particles.ppc0")), ds=float(np.ravel(run.attrs.get("grid.boundaries.match.ds", 0.0))[-1]))


def cut_lines(run):
    """The cuts as printed by the run (<name>.info): one row per cut with t, x_wall before and
    after, x_front, electrons and ions removed, ions among them that had been at the wall. None if
    some are missing: a restart into the same folder starts a new .info file."""
    text = open(glob.glob(os.path.join(run.outdir, "*.info"))[0]).read()
    rows = [[float(v or 0) for v in m.groups()] for m in CUT_LINE.finditer(text)]
    cuts, t = np.array(rows).reshape(-1, 7), run.times()[-1]
    printed = cuts[cuts[:, 0] < t + 0.01]
    return cuts if abs((printed[:, 2] - printed[:, 1]).sum() - run.cut_x(t)) <= 0.5 * run.cut_margin else None


# --------------------------------------------------------------------------- #
#  check
# --------------------------------------------------------------------------- #


def check(d):
    run, meta = open_run(d)
    order, stride, ny = int(run.a("algorithms.deposit.order")), int(run.a("output.particles.stride", 1)), meta["ny"]
    win, cuts, left, tf = Window(run, order), cut_lines(run), pairs_left_out(run), run.times()
    as_is = bool(int(run.a("output.debug.as_is", 0)))
    if stride != 1 or order > 3 or len(run.grid(0)[0]) != win.nx or not {"pX1_1", "pX1_2"} <= set(run.variables("particles")) \
            or as_is != (ny > 1):
        return print(f"{d}: not checked, needs all particles of both species (stride 1, here {stride}), field output "
                     f"without downsampling, shapes up to S3 (here S{order}) and output.debug.as_is = true in 2D, false in 1D")
    dx, ns = float(win.dx), 0.5 * float(run.a("particles.ppc0"))
    K = float(run.a("scales.q0")) / (float(run.a("scales.B0")) * float(run.a("scales.V0"))) * dx
    print(f"{d}: cuts moved the wall ahead by {run.cut_x(tf[-1]):.1f} d_e" + (
        "" if cuts is not None and left else "; the .info file lacks some lines (restart), so the particle number is not checked"))
    n_all = win.nx + int(1.2 * (run.piston_x(tf[-1]) - run.x0) / dx) + 10
    rows, last = [], {k: np.full((ny, n_all), np.nan) for k in ("R", "divB")}
    for ip, t in enumerate(run.times("particles")):
        j = np.where(np.isclose(tf, t, rtol=0, atol=1e-3))[0]
        if not len(j):
            continue
        X1, *F = read_exact(run, "fields", j[0], ["X1"] + [f"f{f}{c}" for f in "EB" for c in (1, 2, 3)])
        X1 = np.ravel(X1)
        n, xmin = len(X1), X1[0] - 0.5 * dx
        E1, E2, E3, B1, B2, B3 = (as_yx(v, n) for v in F)  # (ny, nx)
        xe, xi = (np.ravel(v) for v in read_exact(run, "particles", ip, ["pX1_1", "pX1_2"]))
        if ny > 1:
            E1, E2, B1, B2 = (dx * v for v in (E1, E2, B1, B2))  # as is: contravariant components
            y0 = float(np.ravel(run.attrs["grid.extent"])[2])
            ye, yi = (np.ravel(v) for v in read_exact(run, "particles", ip, ["pX2_1", "pX2_2"]))
            rho = deposit2d((xi - xmin) / dx, (yi - y0) / dx, n, ny, order) - deposit2d((xe - xmin) / dx, (ye - y0) / dx, n, ny, order)
            frho = binomial2d(rho, win.filters)[:, PAD:PAD + n]
        else:
            frho = binomial(deposit((xi - xmin) / dx, n, order) - deposit((xe - xmin) / dx, n, order), win.filters)[None, PAD:PAD + n]
        xw, moved, first = run.piston_x(t), run.cut_x(t), round((xmin - run.x0) / dx)
        # div E on the nodes i dx of the rows, div B at the centres of the cells; both start at the second one
        below, above = (lambda v: v - np.roll(v, 1, axis=0)), (lambda v: np.roll(v, -1, axis=0) - v)
        R = (np.diff(E1, axis=1) + below(E2)[:, 1:] - K * frho[:, 1:]) / (K * ns)
        divB = (np.diff(B1, axis=1)[:, 1:] + above(B2)[:, 1:-1]) / dx
        row = dict(cut=moved > 0, rms=np.nan)
        for name, v, x in (("R", R, xmin + dx * np.arange(1, n)), ("divB", divB, xmin + dx * (np.arange(1, n - 1) + 0.5))):
            inside = x < X1[-1] - meta["ds"] - 5.0
            here, v = first + 1 + np.flatnonzero(inside), v[:, inside]
            change = np.nan_to_num(np.abs(v - last[name][:, here]))
            last[name][:, here] = v
            row[name + " near"], row[name + " all"] = change[:, np.abs(x[inside] - xw) < 5.0].max(), change.max()
            row[name + " rms"] = np.sqrt(np.mean(v ** 2))
        row["fluct"] = np.sqrt(np.mean((frho / ns) ** 2))
        row["miss"] = np.nan
        if cuts is not None and left:
            gone = cuts[cuts[:, 0] < t + 0.01][:, 4:6].sum(axis=0) + left(t)
            row["miss"] = np.abs(np.array([len(xe), len(xi)]) + gone - round(ns * ny * (n + win.cells(t) + moved / dx))).max()
        row["behind"] = (xe < xw - 1e-3).sum() + (xi < xw - 1e-3).sum()
        behind, ahead = X1 < xw - 0.5 * dx, (X1 > xw) & (X1 < xw + 1.0)
        b2, b3 = (v[:, ahead].mean(axis=1, keepdims=True) for v in (B2, B3))
        bt2 = (b2 ** 2 + b3 ** 2).mean()
        row["b"] = (B2[:, behind] * b2 + B3[:, behind] * b3).mean() / bt2 if behind.any() else np.nan
        row["e"] = (E2[:, behind] * b3 - E3[:, behind] * b2).mean() / (run.vp * bt2) if behind.any() else np.nan
        rows.append(row)
        run._cache.clear()
    for name, sel in (("before the first cut", [r for r in rows if not r["cut"]]), ("after it", [r for r in rows if r["cut"]])):
        if sel:
            v = {k: np.array([r[k] for r in sel], float) for k in sel[0]}
            print(f"  {name} ({len(sel)} outputs): Gauss residual {v['R rms'].max():.1e} n_e0 rms (charge fluctuation {v['fluct'].mean():.2f}), "
                  f"changes by at most {v['R near'].max():.1e} near the wall and {v['R all'].max():.1e} anywhere; "
                  + (f"div B {v['divB rms'].max():.1e} B_0 / d_e rms, changes by at most {v['divB near'].max():.1e} near the wall and "
                     f"{v['divB all'].max():.1e} anywhere; " if ny > 1 else "")
                  + (f"particle number off by {v['miss'].max():.0f}; " if cuts is not None and left else "") +
                  f"{v['behind'].max():.0f} particles behind the wall; behind / ahead of it: "
                  f"B_t {np.nanmean(v['b']):.3f} ({np.nanmin(v['b']):.3f} to {np.nanmax(v['b']):.3f}), E_t / v_wall B_t {np.nanmean(v['e']):.3f}")
    if not rows:
        print("  no output with all particles at a field-output step")


# --------------------------------------------------------------------------- #
#  compare
# --------------------------------------------------------------------------- #


def cached(d, name, fn, *args):
    """fn(d, *args) -> dict of arrays, kept in RUN/<name>.npz while the output, the arguments, the settings and fn stay the same."""
    path, newest = os.path.join(d, name + ".npz"), max(map(os.path.getmtime, glob.glob(os.path.join(d, "*", "*.bp"))))
    key = hashlib.md5(pickle.dumps((newest, E_BINS, E_MIN, NEAR, inspect.getsource(fn), args))).hexdigest()
    if not (os.path.exists(path) and str(np.load(path).get("key")) == key):
        print(f"reading {d} ({name})", flush=True)
        np.savez(path + ".new.npz", key=key, **fn(d, *args))
        os.replace(path + ".new.npz", path)
    return dict(np.load(path))


def common_times(runs):
    """Output times that all runs have: of the fields, and of the particles up to the last of those."""
    tf, tp = (reduce(np.intersect1d, [np.round(r.times(k), 2) for r in runs]) for k in ("fields", "particles"))
    if not len(tf) or not (tp <= tf[-1]).any():
        sys.exit("the runs have no output times in common")
    return tf, tp[tp <= tf[-1]]


def outputs(run, kind, times):
    return np.flatnonzero(np.isin(np.round(run.times(kind), 2), times))


def read_fields(d, times):
    """Cuts, wall, front and the fields (averaged over y) at the output times `times`, on the cells of the
    initial grid along x, extended. T2 is twice the temperature across the upstream B, ions plus electrons."""
    run, meta = open_run(d)
    dx, T0, cuts = meta["dx"], meta["T0"], cut_lines(run)
    in_plane = dx if meta["ny"] > 1 and int(run.a("output.debug.as_is", 0)) else 1.0  # as is: contravariant components
    theta, phi = (np.radians(float(run.a(f"setup.B{k}", 0))) for k in ("theta", "phi"))
    across = 1.0 - np.array([np.cos(theta), np.sin(theta) * np.sin(phi), np.sin(theta) * np.cos(phi)]) ** 2
    if cuts is None:
        sys.exit(f"{d}: cuts are missing in the .info file (restart into the same folder)")
    if len(run.grid(0)[0]) != meta["nx"]:
        sys.exit(f"{d}: the field output is downsampled")
    cuts, use = cuts[cuts[:, 0] < times[-1] + 0.01], outputs(run, "fields", times)
    t = run.times()[use]
    n_all = meta["nx"] + int(np.ceil((run.vp * t[-1] + (cuts[:, 2] - cuts[:, 1]).sum()) / dx)) + 1
    out = dict(cuts=cuts, t=t, x=run.x0 + dx * (np.arange(n_all) + 0.5), wall=np.array([run.piston_x(v) for v in t]),
               front=np.full(len(t), np.nan), **{q: np.full((len(t), n_all), np.nan, np.float32) for q in ("n", "B", "V", "Ti", "Te", "T2")})
    names = ["X1", "fN_1", "fN_2", "fB1", "fB2", "fB3"] + [f"fV{c}_{s}" for s in (1, 2) for c in (1, 2, 3)] + \
        [f"fT{c}{c}_{s}" for s in (1, 2) for c in (1, 2, 3)]
    for i, o in enumerate(use):
        for k in range(0, len(names), 10):  # bpls takes at most ~10 names per call
            run.raw("fields", o, names[k:k + 10])
        x = run.grid(o)[0]
        j = round((x[0] - out["x"][0]) / dx)
        n = sc.yavg(run.f(o, "fN_2")) / run.n_s0
        B = np.sqrt(sum((run.f(o, f"fB{c}") * u) ** 2 for c, u in ((1, in_plane), (2, in_plane), (3, 1.0))))
        for q, v in (("n", n), ("B", sc.yavg(B)), ("V", sc.yavg(run.f(o, "fV1_2"))),
                     ("Ti", sc.temp_yavg(run, o, 2) / T0), ("Te", sc.temp_yavg(run, o, 1) / T0),
                     ("T2", sum(a * sc.temp_yavg(run, o, s, (c + 1,)) for c, a in enumerate(across) for s in (1, 2)) / T0)):
            out[q][i, j:j + len(x)] = v
        above = np.where(sc.smooth(n, round(1.0 / dx)) > 2.0)[0]
        out["front"][i] = x[above[-1]] if len(above) else np.nan
        run._cache.clear()
    return out


def read_ions(d, times, f, walls):
    """Ions near the front (energy spectrum, number above E_MIN) at the output times `times` and, for the wall
    of every run in `walls`, how close to the front [d_i] the ions come that have been at it since the first cut,
    and how many of those near the front above E_MIN they are.
    In the run itself these are the ions labelled there; in the run without cuts, those that have been behind
    the place of that wall, i.e. as far behind the front. f and walls: t, front, wall, cuts from read_fields."""
    run, meta = open_run(d)
    di, tp, use, stride = meta["di"], times, outputs(run, "particles", times), int(run.a("output.particles.stride", 1))
    front, g, spec, above = np.interp(tp, f["t"], f["front"]), 1.0 / np.sqrt(1.0 - run.vp ** 2), [], []
    names, ranks = ["pX1_2", "pU1_2", "pU2_2", "pU3_2", "pPLDR0_2", "pIDX_2"], 1
    if "pRNK_2" in run.variables("particles"):  # with MPI every rank counts its own ions
        names, ranks = names + ["pRNK_2"], 1 + int(run.raw("particles", 0, ["pRNK_2"])[0].max())
    # the numbers of the ions grow with time; in the output are the multiples of the stride
    n_id = ranks * (1 + int(max(run.raw("particles", o, ["pIDX_2"])[0].max() for o in use[[0, -1]])) // stride)
    closest = {k: np.full(n_id, np.nan, np.float32) for k in walls}
    energy, returned = {k: np.zeros(n_id, np.float32) for k in walls}, {k: np.zeros((len(tp), len(E_MIN))) for k in walls}
    ahead = {k: smooth_front(f, meta) - smooth_front(w, meta) for k, w in walls.items()}  # of the front in the other run
    last_x, last_v = np.full(n_id, np.nan), np.zeros(n_id)  # at the output before
    for i, (t, o) in enumerate(zip(tp, use)):
        x, u1, u2, u3, label, ion, *rank = (np.ravel(v) for v in run.raw("particles", o, names))
        run._cache.clear()
        ion, gamma = (ion // stride * ranks + sum(rank)).astype(int), np.sqrt(1.0 + u1 ** 2 + u2 ** 2 + u3 ** 2)
        E, v = (g * (gamma - run.vp * u1) - 1.0) / (g - 1.0), u1 / gamma
        near = np.abs(x - front[i]) < NEAR * di
        spec.append(np.histogram(E[near], E_BINS)[0])
        above.append([(E[near] > e).sum() for e in E_MIN])
        for k, w in walls.items():
            t0 = w["cuts"][0, 0]
            if t <= t0:
                continue
            if k == os.path.basename(d):
                new = label > t0
            else:
                new = x < (w["wall"] + ahead[k])[np.searchsorted(w["t"], t + 0.02) - 1]
                for c in w["cuts"]:  # behind the new wall at a cut since the last output
                    if i and tp[i - 1] < c[0] <= t:
                        there = between(tp[i - 1], last_x[ion], last_v[ion], t, x, v, c[0])
                        new |= there < c[2] + np.interp(c[0], w["t"], ahead[k])
            new = ion[new]
            closest[k][new] = np.where(np.isnan(closest[k][new]), np.inf, closest[k][new])
            dist = (front[i] - x) / di
            nearer = dist < closest[k][ion]  # false for ions that have not been at the wall
            closest[k][ion[nearer]], energy[k][ion[nearer]] = dist[nearer], E[nearer]
            returned[k][i] = [(E[near & np.isfinite(closest[k][ion])] > e).sum() for e in E_MIN]
        last_x[:] = np.nan
        last_x[ion], last_v[ion] = x, v
    out = dict(tp=tp, spec=np.array(spec), above=np.array(above), stride=stride,
               norm=stride * meta["dx"] / (0.5 * meta["ppc"] * meta["ny"] * di))  # -> n_0 d_i
    for k in walls:
        at = np.isfinite(closest[k])
        out[f"closest {k}"], out[f"energy {k}"], out[f"returned {k}"] = closest[k][at], energy[k][at], returned[k]
    return out


def between(ta, xa, va, tb, xb, vb, t):
    """Position at time t from positions and velocities at ta and tb (cubic)."""
    h, s = tb - ta, (t - ta) / (tb - ta)
    return ((1 + 2 * s) * xa + s * h * va) * (1 - s) ** 2 + ((3 - 2 * s) * xb - (1 - s) * h * vb) * s ** 2


def smooth_front(f, meta):
    """Running mean of the front over 0.25 / Omega_ci, or one output if that is longer (of its distance from
    a straight line)."""
    ok = np.isfinite(f["front"])
    line = np.polyval(np.polyfit(f["t"][ok], f["front"][ok], 1), f["t"])
    return sc.smooth_series(f["t"] * meta["wci"], f["front"] - line) + line


def behind_front(f, q, meta):
    """f[q] at the distances XI [d_i] from the front: array (t, XI)."""
    return np.array([np.interp(x0 + XI * meta["di"], f["x"], row, left=np.nan, right=np.nan)
                     for x0, row in zip(np.nan_to_num(smooth_front(f, meta), nan=-1e9), f[q])])


def shock_metrics(f, ions, meta, start):
    """Shock metrics from the time `start` on (see the header), temperatures in T_0."""
    w, di = f["t"] >= start, meta["di"]
    xi = f["x"][None, :] - f["front"][:, None]
    near = (xi > -8 * di) & (xi < -2 * di)
    out = dict(v_sh=np.polyfit(f["t"][w], f["front"][w], 1)[0])
    for q in ("n", "B", "Ti", "Te", "T2"):
        out[q] = np.nanmean(np.where(near, f[q], np.nan)[w])
    over = [np.nanmax(np.where((s > -2 * di) & (s < di), sc.smooth(b, round(1.0 / meta["dx"])), np.nan)) if np.isfinite(x) else np.nan
            for s, b, x in zip(xi, np.nan_to_num(f["B"], nan=1.0), f["front"])]
    out["over_t"] = sc.smooth_series(f["t"] * meta["wci"], np.array(over))
    out["over"], out["amp"] = np.nanmean(out["over_t"][w]), np.nanstd(out["over_t"][w])
    above = ions["norm"] * ions["above"][ions["tp"] >= start].mean(axis=0)
    return out | {f"E{k}": v for k, v in enumerate(above)}


def arrival(full, ions, meta, cut):
    """Fast speed across B in the downstream (gamma = 2, with the pressure across B), and when a fast
    wave from the first cut, which moves at v_p + c_f, reaches the front."""
    v = shock_metrics(full, ions, meta, cut[0])
    c_f = np.sqrt((meta["vA"] * v["B"] / meta["Bmag"]) ** 2 / v["n"] + v["T2"] * meta["T0"] / meta["mime"])
    return c_f, cut[0] + (cut[3] - cut[2]) / (c_f + meta["vp"] - v["v_sh"])


def rms(v):
    """rms in per cent, without nan"""
    return 100 * np.sqrt(np.nanmean(np.square(v)))


METRICS = [("v_sh", "shock speed [c]"), ("n", "n_i / n_0"), ("B", "B / B_0"), ("Ti", "T_i / T_0"), ("Te", "T_e / T_0"),
           ("over", "overshoot B / B_0"), ("amp", "  its amplitude in time")] + \
          [(f"E{j}", f"ions above {e:g} E_p [n_0 d_i]") for j, e in enumerate(E_MIN)]


def compare(a):
    a.full, a.runs, twins = a.full.rstrip("/"), [r.rstrip("/") for r in a.runs], [a.twin.rstrip("/")] if a.twin else []
    names, short = [a.full] + twins + a.runs, os.path.basename
    if len(set(map(short, names))) < len(names) or len(a.runs) > 4:
        sys.exit("the runs need different names, and there can be at most 4 with cuts")
    if a.out:
        os.makedirs(a.out, exist_ok=True)
    m = open_run(a.full)[1]
    runs = [open_run(d)[0] for d in names]
    tf, tp = common_times(runs)
    print(f"{len(tf)} field and {len(tp)} ion outputs that all runs have, up to t = {tf[-1] * m['wci']:.1f} / Omega_ci")
    for d, r in zip(names, runs):
        if len(r.times()) > len(tf):
            print(f"  WARNING: {short(d)} has {len(r.times()) - len(tf)} more field outputs, which are left out")
    with ProcessPoolExecutor(4) as pool:
        f = dict(zip(names, pool.map(cached, *zip(*[(d, "cut_fields", read_fields, tf) for d in names]))))
        for d in [d for d in a.runs if not len(f[d]["cuts"])]:
            print(f"{short(d)}: no cut until t = {tf[-1] * m['wci']:.1f} / Omega_ci, left out")
            a.runs.remove(d)
            names.remove(d)
        track = {d: {q: f[d][q] for q in ("t", "front", "wall", "cuts")} for d in names}
        jobs = [(d, "cut_ions" + "".join("_" + short(r) for r in walls if r != d), read_ions, tp, track[d], {short(r): track[r] for r in walls})
                for d in names for walls in [a.runs if d == a.full else [d] if d in a.runs else []]]
        ions = dict(zip(names, pool.map(cached, *zip(*jobs))))
    t, wci, di, vp, full, start, diff = f[a.full]["t"], m["wci"], m["di"], m["vp"], f[a.full], {}, {}
    front, B = {d: smooth_front(f[d], m) for d in names}, {d: behind_front(f[d], "B", m) for d in names}
    V = behind_front(full, "V", m) / vp
    for d in a.runs:
        cuts = f[d]["cuts"]
        before, since = t < cuts[0, 0], t >= cuts[0, 0]
        c_f, arrive = arrival(full, ions[a.full], m, cuts[0])
        late = arrive > t[-1] - 2.0 / wci
        start[d] = cuts[0, 0] if late else arrive
        same = np.array_equal(f[d]["front"][before], full["front"][before], equal_nan=True)
        print(f"\n{short(d)}: {len(cuts)} cuts from t = {cuts[0, 0] * wci:.1f} / Omega_ci on; "
              + (f"the front before is {'' if same else 'not '}the same as that of {short(a.full)}; " if before.any() else "")
              + f"the wall can act on the front from t = {arrive * wci:.1f} on (fast speed {c_f:.3f} c)"
              + (", too late for this run: averages from the first cut on" if late else ""))
        v = {k: shock_metrics(f[k], ions[k], m, start[d]) for k in [d, a.full] + twins}
        ref = v[a.full]
        for k, label in METRICS:
            off = {q: f"{100 * (v[q][k] / ref[k] - 1):+5.1f}%" if ref[k] else "-" for q in [d] + twins}
            print(f"  {label:32s} {v[d][k]:9.4f}   full {ref[k]:9.4f}   difference {off[d]}" + "".join(f"   (other seed {off[q]})" for q in twins))
        # distance from the front [d_i]: of the wall, and how far a fast wave from the first cut has come
        wall, come = ((q / di)[:, None] for q in (f[d]["wall"] - front[d], cuts[0, 2] + (vp + c_f) * (t - cuts[0, 0]) - front[a.full]))
        w, one, off = t >= start[d], since & (t < (cuts[1, 0] if len(cuts) > 1 else np.inf)), {}
        at_wall = np.where((XI > wall) & (XI < wall + 1), 1.0, np.nan)[since]
        for k in [d] + twins:
            ahead, q = (f[k]["front"] - full["front"])[w] / di, B[k] / B[a.full] - 1
            smooth = np.apply_along_axis(sc.smooth, 1, q, round(1.0 / (XI[1] - XI[0])))
            diff[d, k] = np.where(since[:, None] & (XI > wall + 0.5) & (XI < np.minimum(come, -2)), smooth, np.nan)
            off[k] = rms(diff[d, k][one]), rms(np.nanmean(at_wall * q[since], axis=1)), rms(diff[d, k][w][:, XI > -8])
            print(f"  {'other seed' if k in twins else 'cut run   '} against full: front {np.nanmean(ahead):+.2f} d_i ahead on average, "
                  f"{np.nanmax(np.abs(ahead)):.2f} away at most; overshoot history off by "
                  f"{rms((v[k]['over_t'] - ref['over_t'])[w]) / 100 / ref['amp']:.2f} of its amplitude")
        for i, place in enumerate(("between the first and the second cut, where the wave of the first has come",
                                   "in the first d_i ahead of the wall, since the first cut",
                                   "2-8 d_i behind the front" + (", where the wave of the first cut has come" if late else ""))):
            others = "".join(f" (other seed {off[q][i]:4.1f}%)" for q in twins)
            if np.isfinite(off[d][i]):
                print(f"  |B| off by {off[d][i]:4.1f}% rms{others} {place}")
        flow = np.nanmean(at_wall * V[since], axis=1)
        print(f"  as far behind the front as the wall, the plasma of {short(a.full)} moves at {np.nanmean(flow):.3f} v_p on average, "
              f"{rms(flow - 1):.1f}% rms off")
        at_wall = np.where(XI > wall + 0.1, 1.0, np.nan)[since] * at_wall  # without the cell that the wall is in
        there = [[np.nanmean(at_wall * behind_front(r, q, m)[since]) for q in ("n", "Ti", "Te")] for r in (f[d], full)]
        print("  in the first d_i ahead of the wall, against the same place there: "
              + ", ".join(f"{name} {100 * (u / v - 1):+.1f}%" for name, u, v in zip(("n_i", "T_i", "T_e"), *there)))
        for k in (d, a.full):
            c, e = ions[k][f"closest {short(d)}"], ions[k][f"energy {short(d)}"]
            every = f" (one in {ions[k]['stride']} followed)" if ions[k]["stride"] > 1 else ""
            print(f"  ions that {'hit the wall' if k == d else 'have been behind its place in ' + short(a.full)}: {len(c)}{every}, of which "
                  + ", ".join(f"{(c < D).sum()} later within {D:g} d_i of the front" for D in (5, 3, 0))
                  + (f"; closest {c.min():.1f} d_i (E = {e[np.argmin(c)]:.1f} E_p)" if len(c) else ""))
            back, there = (ions[k][q][tp >= start[d]].sum(axis=0) for q in (f"returned {short(d)}", "above"))
            print("    they are " + " and ".join(f"{100 * b / max(n, 1):.2g}% of those above {e:g} E_p" for b, n, e in zip(back, there, E_MIN))
                  + f" within {NEAR:g} d_i of the front")
    if a.out and a.runs:
        V[XI * di + front[a.full][:, None] < full["wall"][:, None] + 0.5 * di] = np.nan  # behind the piston
        plot(a, f, ions, m, twins, start, diff, front, V)


def plot(a, f, ions, m, twins, start, diff, front, V):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#999999",
                         "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "axes.axisbelow": True})
    names, di, wci, first = [a.full] + twins + a.runs, m["di"], m["wci"], min(a.runs, key=lambda d: f[d]["cuts"][0, 0])
    colour = dict(zip(names, ["#191919"] + ["#9c9c9c"] * len(twins) + ["#257de0", "#f47230", "#00b894", "#6a4ce2"]))
    kept = {d: (open_run(d)[0].downstream_length / di, open_run(d)[0].cut_margin / di) for d in a.runs}
    same = len(set(k[0] for k in kept.values())) < len(kept)
    label = {d: f"cut to {kept[d][0]:g} $d_i$" + f" ({os.path.basename(d)})" * same for d in a.runs} | \
        {a.full: "full downstream"} | {k: "full, other seed" for k in twins}
    full, t = f[a.full], f[a.full]["t"]
    since, shown = t >= f[first]["cuts"][0, 0], XI > -max(map(sum, kept.values()))

    fig, axs = plt.subplots(2, 3, figsize=(15.5, 7.5))
    for d in names:
        kw = dict(color=colour[d], lw=1.6, label=label[d])
        axs[0, 1].plot((t * wci)[since], shock_metrics(f[d], ions[d], m, t[0])["over_t"][since], **kw)
        if d == a.full:
            continue
        run = d if d in a.runs else first  # the other seed over the longest range
        axs[0, 0].plot(t * wci, (f[d]["front"] - full["front"]) / di, **kw)
        mine, ref = (ions[k]["norm"] * ions[k]["spec"][ions[k]["tp"] >= start[run]].mean(axis=0) for k in (d, a.full))
        enough = ions[a.full]["spec"][ions[a.full]["tp"] >= start[run]].sum(axis=0) > 50
        axs[1, 0].semilogx(np.sqrt(E_BINS[1:] * E_BINS[:-1])[enough], (mine / np.where(enough, ref, 1))[enough], **kw)
        off = diff[d, d] if d in a.runs else np.nanmean([diff[r, d] for r in a.runs], axis=0)  # (the same where both have it)
        axs[1, 2].plot(XI[shown], [rms(v) if np.isfinite(v).sum() > 20 else np.nan for v in off.T[shown]], **kw)
    axs[0, 2].fill_between(XI[shown], *np.nanquantile(V[since][:, shown], (0.1, 0.9), axis=0), color="#191919", alpha=0.15, lw=0)
    axs[0, 2].plot(XI[shown], np.nanmean(V[since][:, shown], axis=0), color="#191919", lw=1.6)
    for d in a.runs:
        axs[0, 2].axvspan(-sum(kept[d]), -kept[d][0], color=colour[d], alpha=0.25, lw=0)
        axs[0, 2].annotate("wall", (-kept[d][0], 1.0), (3, 4), xycoords=("data", "axes fraction"), textcoords="offset points", fontsize=8)
        for k, ls in ((d, "-"), (a.full, ":")):
            c = np.sort(ions[k][f"closest {os.path.basename(d)}"])
            axs[1, 1].semilogy(c, (np.arange(len(c)) + 1) / len(c), color=colour[d], lw=1.6, ls=ls, label=label[d] if k == d else None)
    axs[0, 0].set(xlabel=r"$t\,\Omega_{ci}$", ylabel="front, minus that of the full run [$d_i$]", title="Shock position")
    mean = r" (mean over 0.25$\,\Omega_{ci}^{-1}$)" if (t[1] - t[0]) * wci < 0.16 else ""  # see smooth_series
    axs[0, 1].set(xlabel=r"$t\,\Omega_{ci}$", ylabel=r"overshoot, max $B/B_0$" + mean, title="Reformation")
    axs[0, 2].set(xlabel="$x$ - front [$d_i$]", ylabel="$V_x$ of the ions [$v_p$], mean and 10-90% range",
                  title="Full run: plasma velocity behind the front\n")
    axs[1, 0].set(xlabel="ion energy in the frame of the piston [$E_p$]", ylabel="ions, relative to the full run", ylim=(0, 1.6),
                  title=f"Ions within {NEAR:g} $d_i$ of the front")
    axs[1, 1].set(xlabel="closest they come to the front [$d_i$ behind it]", ylabel="fraction of these ions",
                  title="Ions that hit the wall\n(dotted: ions of the full run from behind its place)")
    axs[1, 2].set(xlabel="$x$ - front [$d_i$]", ylabel=r"$|B|$ against the full run, rms [%]", ylim=(0, None),
                  title="Difference downstream")
    axs[0, 1].margins(y=0.15)
    for ax in axs.flat:
        if ax is not axs[0, 2]:
            ax.legend(frameon=False, fontsize=8, ncol=2 if ax is axs[0, 1] else 1)
    fig.tight_layout(w_pad=2)
    fig.savefig(os.path.join(a.out, "downstream_cut.png"), dpi=115)

    # distance-time maps of the difference in |B|
    cmap = LinearSegmentedColormap.from_list("div", ["#1f5fae", "#efefef", "#c43a3b"])
    fig, axs = plt.subplots(1 + len(twins), len(a.runs), figsize=(4.0 * len(a.runs) + 1.2, 3.6 * (1 + len(twins))), squeeze=False,
                            sharex=True, sharey=True, layout="constrained")
    for j, d in enumerate(a.runs):
        for i, k in enumerate([d] + twins):
            ax = axs[i, j]
            im = ax.pcolormesh(XI[shown], t * wci, 100 * diff[d, k][:, shown], cmap=cmap, vmin=-20, vmax=20, rasterized=True)
            ax.plot((f[d]["wall"] - front[d]) / di, t * wci, color="#191919", lw=0.8)
            ax.set(xlim=(XI[shown][0], 0), title=label[k] + (f"\n(ahead of the wall for {label[d][7:]})" if k in twins else ""))
            ax.grid(False)
    fig.supxlabel("$x$ - front [$d_i$]")
    fig.supylabel(r"$t\,\Omega_{ci}$")
    fig.colorbar(im, ax=axs, label="$|B|$ against the full run [%]", extend="both")
    fig.savefig(os.path.join(a.out, "downstream_cut_maps.png"), dpi=115)
    print(f"\nfigures: {a.out}/downstream_cut.png, downstream_cut_maps.png")


def main():
    warnings.filterwarnings("ignore", "Mean of empty slice|All-NaN|invalid value|divide by zero", RuntimeWarning)
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    q = sub.add_parser("check")
    q.add_argument("runs", nargs="+")
    q = sub.add_parser("compare")
    q.add_argument("full")
    q.add_argument("runs", nargs="+")
    q.add_argument("--twin")
    q.add_argument("--out", help="folder for the figures")
    a = p.parse_args()
    if a.cmd == "check":
        for d in a.runs:
            check(d.rstrip("/"))
    else:
        compare(a)


if __name__ == "__main__":
    main()
