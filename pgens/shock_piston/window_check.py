#!/usr/bin/env python3
"""
Check moving-window runs against the same shock in a fixed box (1D or 2D).

    python window_check.py REF RUN [RUN ...] [--order 3] [--out DIR]

REF and RUN are run folders with meta.json and a `done` marker, as written by
shock_compare.py (REF: the fixed box; RUN: window runs, e.g. with different
setup.window_lag). 2D runs (meta.json "dim": 2 and "ny") are compared through
y-averages, plus the fluctuations of check 5. The checks:

1. Shock: the phase B metrics of shock_compare.py, RUN against REF, and the
   downstream T_e against time: a window's shock reaches the plasma that came
   in through x_max part-way through the run, which the averages hide.
2. Particle number: the window keeps all the plasma it has swept up, so every
   particle snapshot must hold n_s0 (L_box + shifted length) per species, minus
   the pairs that setup.compensate_stopped_ions has left out (the run prints
   them to <name>.info).
3. Seam at x_max: time-averaged n_i, T_e (also perpendicular and parallel to
   B, which is right for theta_Bn = 90 only), B_z and E_y near x_max (fresh
   plasma enters there, inside the MATCH layer and the refresh band).
4. Gauss's law near the piston. The deposits conserve charge, and the plasma
   starts neutral (both species are injected at the same positions; E = 0),
   so div E = k F^N rho at every node at all times: rho deposited with the
   particle shape, F^N the current filter, k a units factor (fitted in the
   bulk: nodes that were never in the MATCH layer). The exceptions are the
   first cells at the CONDUCTOR boundary, where current in the ghost cells is
   dropped and the filter mirrors the current, and nodes that have been at
   x_max: the x_max edge leaves a residual at every window shift, and in 2D
   runs made before the layer damped only the y-mean of E_y, the layer left
   a larger one (it damped all of E_y, which also holds the plasma's own
   field along y). The residual R = div E - k F^N rho near the piston shows
   whether charge is lost there. The table also gives it for the plasma that
   came in through x_max, against the charge fluctuation of upstream plasma
   that never crossed the layer: the plasma that did screens a frozen
   residual with a static charge of its own, so its own charge fluctuation
   grows with the residual. Needs particle output with stride 1 on
   field-output steps (step-based `interval`s, the particle one a multiple
   of the field one).
   In 2D the check uses y-averages: the y-weights of the shape sum to 1 and
   the filter's y-passes keep the y-mean, so <div E>_y = k F^N <rho>_y holds
   node by node in x, with the 1D filter and its mirror rules. It is repeated
   without the y-average, per cell: entity writes E_x at cell centres as the
   mean of its two Yee values along y and E_y as the mean of its two along x,
   so the mean of div E = k F^N rho over the four nodes of cell (i, j) is
   (Ex[i+1] - Ex[i-1]) / 2 + (Ey[j+1] - Ey[j-1]) / 2 = k <F^N rho>_4 nodes,
   with rho deposited on the 2D nodes and F^N the 2D filter (1-2-1 along x
   and y in each pass). The table gives its k_y != 0 part. The differences
   over two cells make this check blind near the grid scale (wavelength
   2 cells).
5. Field fluctuations at x_max, in the upstream only (more than SHOCK_CLEAR
   ahead of the shock): the energy of each field component against the
   distance below x_max, split into the y-mean part (k_y = 0, its variance
   in time) and the rest (k_y != 0, 2D only), in RUN and REF. The MATCH layer
   damps E_z and B, and E_y (in 2D only its y-mean), but not E_x. In 2D, E_x
   and E_y are also part of the electromagnetic waves with k_y != 0
   (together with B_z when B is along z), so if leaving them undamped spoiled
   the absorption, those components would pile up in front of the layer at
   k_y != 0, and the whole box would keep more of that noise than REF. A second table (2D) takes the k_y != 0
   part at the snapshots both runs have: front/far band in each run, and the
   front band late against early in the run (a build-up in time). It is the
   one to read for a window run: its far band is upstream only early on.

Writes window_check.md, window_check.png and (2D) window_fluct.png to --out
(default: the parent folder of the first RUN). The slow passes over the
output are cached in each run folder (window_check.pkl).
"""

import argparse
import json
import math
import os
import pickle
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import shock_compare as sc  # noqa: E402

PAD = 16  # extra nodes on each side of the deposit array
ORDER = {"zz": 1, "s2": 2, "s3": 3}  # particle shape of each build (meta.json "kind")
T_SEAM = 1.0  # [1/Omega_ci] average the seam profiles and fluctuations over t >= T_SEAM
SEAM_DE = 60.0  # [d_e] extent of the seam profiles below x_max
SHOCK_CLEAR = 60.0  # [d_e] fluctuations only this far ahead of the shock (past the foot)
FIELDS = (("fE1", "E_x"), ("fE2", "E_y"), ("fE3", "E_z"), ("fB1", "B_x"), ("fB2", "B_y"),
          ("fB3", "B_z"))
CACHE_VERSION = 3  # part of the window_check.pkl key: bump when gauss() or boundary() change
LEFT_OUT_LINE = re.compile(r"stopped ions at t = ([\d.]+): (\d+) pairs left out at x_max \(\d+ since t = ([\d.]+)\)")


def regions(ds):
    """Distance bands below x_max [d_e] for the fluctuation summary."""
    return {"layer": (3.0, ds - 3.0),        # inside the MATCH layer, clear of the band
            "front": (ds + 2.0, ds + 30.0),  # just in front of the layer
            "far": (ds + 60.0, ds + 120.0)}  # well inside the box


def read_exact(run, kind, i, names):
    """Variables at full float32 precision (bpls prints ~6 digits by default),
    in their stored shape."""
    if run.io.name != "bpls":
        return [np.asarray(v, dtype=float) for v in run.raw(kind, i, names)]
    out = []
    for n in names:
        vals, on, shape = [], False, None
        for line in run.io._run([run.files[kind][i], "-y", "-n", "100000000",
                                 "-f", "%.9g", "-d", n]):
            m = run.io._header.match(line)
            if m:
                on = m.group(2) == n
                if on and m.group(3) != "scalar":
                    shape = tuple(int(s) for s in m.group(5).split(","))
            elif on and line.strip() and not line.lstrip().startswith(";"):
                vals += line.split()
        v = np.array(vals, dtype=float)
        out.append(v.reshape(shape) if shape and v.size == math.prod(shape) else v)
    return out


def as_yx(arr, nx):
    """A field as (ny, nx), whatever order it is stored in."""
    arr = np.asarray(arr)
    if arr.ndim == 1:
        return arr[None, :]
    return arr if arr.shape[-1] == nx else arr.T


def shape_weights(xc, order):
    """[(node index, weight)] of each particle at cell coordinate xc (nodes at
    integers), as the deposit kernels weight the charge: S1 (zigzag), S2 or S3
    (Esirkepov)."""
    if order == 2:
        i, offs = np.floor(xc + 0.5).astype(int), (-1, 0, 1)
    elif order == 3:
        i, offs = np.floor(xc).astype(int), (-1, 0, 1, 2)
    else:
        i, offs = np.floor(xc).astype(int), (0, 1)
    out = []
    for m in offs:
        r = np.abs(xc - (i + m))
        if order == 2:
            w = np.where(r < 0.5, 0.75 - r**2, np.where(r < 1.5, 0.5 * (1.5 - r) ** 2, 0.0))
        elif order == 3:
            w = np.where(r < 1, 2 / 3 - r**2 + 0.5 * r**3, np.where(r < 2, (2 - r) ** 3 / 6, 0.0))
        else:
            w = np.maximum(1.0 - r, 0.0)
        out.append((i + m, w))
    return out


def deposit(xc, n, order):
    """Shape-weighted particle count per node (array index j + PAD = node j)."""
    size = n + 1 + 2 * PAD
    rho = np.zeros(size)
    for j, w in shape_weights(xc, order):
        idx = j + PAD
        if idx.min() < 0 or idx.max() >= size:
            sys.exit("particle outside the box")
        rho += np.bincount(idx, weights=w, minlength=size)
    return rho


def deposit2d(xc, yc, n, ny, order):
    """As deposit, on the (ny, n + 1 + 2 PAD) nodes of a 2D box periodic in y."""
    size = n + 1 + 2 * PAD
    rho = np.zeros(ny * size)
    wy = [(np.mod(j, ny), w) for j, w in shape_weights(yc, order)]
    for jx, wx in shape_weights(xc, order):
        idx = jx + PAD
        if idx.min() < 0 or idx.max() >= size:
            sys.exit("particle outside the box")
        for jy, w in wy:
            rho += np.bincount(jy * size + idx, weights=wx * w, minlength=ny * size)
    return rho.reshape(ny, size)


def binomial(a, passes):
    """`passes` 1-2-1 passes along the last axis (free space: zero padding)."""
    for _ in range(passes):
        b = a.copy()
        b[..., 1:-1] = 0.5 * a[..., 1:-1] + 0.25 * (a[..., :-2] + a[..., 2:])
        a = b
    return a


def binomial2d(a, passes):
    """entity's 2D filter: each pass is 1-2-1 along x (zero padding) and y (periodic)."""
    for _ in range(passes):
        b = binomial(a, 1)
        a = 0.5 * b + 0.25 * (np.roll(b, 1, axis=0) + np.roll(b, -1, axis=0))
    return a


class Window:
    """Window position as in pgen.hpp: WindowCells(t)."""

    def __init__(self, run, order):
        a = run.a
        self.on = bool(int(float(a("setup.moving_window", 0) or 0)))
        ext = np.ravel(np.asarray(run.attrs["grid.extent"], dtype=float))
        self.nx = int(np.ravel(np.asarray(run.attrs["grid.resolution"]))[0])
        self.x0, self.x1 = ext[0], ext[1]
        self.dx = np.float32((ext[1] - ext[0]) / self.nx)
        self.vp = np.float32(a("setup.piston_velocity"))
        self.t0 = float(a("setup.piston_start", 0.0))
        self.ghosts = 2 if order <= 1 else (order + 1) // 2 + 1
        self.filters = int(a("algorithms.current_filters"))
        self.lag = int(a("setup.window_lag", self.ghosts + 1 + self.filters))
        rw = a("setup.refresh_width", None)
        self.refresh = float(rw) if rw is not None else None  # None: the pgen default

    def cells(self, t):
        if not self.on:
            return 0
        travel = float(self.vp) * max(t - self.t0, 0.0)
        c = math.floor(travel / float(self.dx)) - self.lag
        return (c // self.ghosts) * self.ghosts if c > 0 else 0


def pairs_left_out(run):
    """Electron-ion pairs left out for stopped ions (setup.compensate_stopped_ions) up to
    time t, as a function of t, from the lines in <name>.info. None if some are missing:
    a restart starts a new .info file."""
    def switched_on(f):
        return int(np.ravel(run.io.attributes(f).get("setup.compensate_stopped_ions", 0))[0]) > 0

    if not switched_on(run.files["fields"][-1]):
        return lambda t: 0
    path = os.path.join(run.outdir, f"{run.a('simulation.name')}.info")
    text = open(path).read() if os.path.exists(path) else ""
    lines = np.array([m.groups() for m in LEFT_OUT_LINE.finditer(text)], dtype=float).reshape(-1, 3)
    start = lines[:, 2].min() if len(lines) else np.inf  # the lines count from here on
    before = [f for f, t in zip(run.files["fields"], run.times()) if t < start]
    if start > 0 and (not before or switched_on(before[-1])):
        return None
    return lambda t: int(lines[lines[:, 0] < t + 0.01, 1].sum())


def cached(d, name, key, fn):
    """fn(), cached as `name` in d/window_check.pkl (dropped when `done` is newer)."""
    pk = os.path.join(d, "window_check.pkl")
    store = {}
    if os.path.exists(pk) and os.path.getmtime(pk) > os.path.getmtime(os.path.join(d, "done")):
        with open(pk, "rb") as f:
            store = pickle.load(f)
    if name in store and store[name][0] == key:
        return store[name][1]
    print(f"{name}: {os.path.basename(d)}", flush=True)
    val = fn()
    store[name] = (key, val)
    with open(pk, "wb") as f:
        pickle.dump(store, f)
    return val


def gauss(run, meta, order, r):
    """Particle number and Gauss residual at every particle snapshot that has a
    field snapshot (r: the run's shock analysis, for the upstream). Returns
    (result, "") or (None, why the output cannot be used)."""
    win = Window(run, order)
    stride = int(run.a("output.particles.stride", 1))
    if stride != 1:
        return None, f"the particle output has stride {stride} (needs 1)"
    if run.cut_margin:
        return None, "the run has cuts of the downstream (use downstream_cut.py check)"
    tf, tp = run.times("fields"), run.times("particles")
    ny = int(meta.get("ny", 1))
    ns = 0.5 * meta["ppc"]  # particles per cell per species (upstream)
    ds = meta["ds"]
    snaps = []
    for ip, t in enumerate(tp):
        jf = np.where(np.isclose(tf, t, rtol=0, atol=1e-6 * max(t, 1.0)))[0]
        if not len(jf):
            continue
        X1, E1 = read_exact(run, "fields", jf[0], ["X1", "fE1"])
        X1 = np.ravel(X1)
        n = len(X1)
        E1 = as_yx(E1, n)
        E1m = E1.mean(axis=0)  # 2D: the y part of div E averages out
        xe, xi = (np.ravel(v) for v in read_exact(run, "particles", ip, ["pX1_1", "pX1_2"]))
        dx = (X1[-1] - X1[0]) / (n - 1)
        xmin = X1[0] - 0.5 * dx
        # y-average per x node (2D): every particle's y-weights sum to 1
        rho = (deposit((xi - xmin) / dx, n, order) - deposit((xe - xmin) / dx, n, order)) / ny
        s = dict(t=t, xn=xmin + dx * np.arange(1, n), xmin=xmin, dx=dx,
                 divE=E1m[1:] - E1m[:-1],  # E1[j] sits at j + 1/2: div E at nodes 1 .. n-1
                 frho=binomial(rho, win.filters)[PAD + 1:PAD + n],
                 xp=run.piston_x(t),
                 npart=(len(xe), len(xi)), expect=round(ns * ny * (win.nx + win.cells(t))))
        if ny > 1:
            # without the y-average: entity writes E_x at cell centres as the mean of its
            # two Yee values along y, and E_y as the mean of its two along x, so the mean
            # of div E = k F rho over the four nodes of cell (i, j) is
            # (Ex[i+1] - Ex[i-1]) / 2 + (Ey[j+1] - Ey[j-1]) / 2 = k <F rho>_4 nodes
            X2, E2 = read_exact(run, "fields", jf[0], ["X2", "fE2"])
            X2 = np.ravel(X2)
            dy = (X2[-1] - X2[0]) / (ny - 1)
            ymin = X2[0] - 0.5 * dy
            ye, yi = (np.ravel(v) for v in read_exact(run, "particles", ip, ["pX2_1", "pX2_2"]))
            r2 = deposit2d((xi - xmin) / dx, (yi - ymin) / dy, n, ny, order) - \
                deposit2d((xe - xmin) / dx, (ye - ymin) / dy, n, ny, order)
            f2 = binomial2d(r2, win.filters)[:, PAD:PAD + n + 1]  # nodes 0 .. n
            a4 = 0.25 * (f2[:, :-1] + f2[:, 1:])
            s["a4"] = a4 + np.roll(a4, -1, axis=0)
            E2 = as_yx(E2, n)
            div2 = np.full((ny, n), np.nan)
            div2[:, 1:-1] = 0.5 * (E1[:, 2:] - E1[:, :-2])
            s["div2"] = div2 + 0.5 * (np.roll(E2, -1, axis=0) - np.roll(E2, 1, axis=0))
            s["xc"] = xmin + dx * (np.arange(n) + 0.5)
        snaps.append(s)
        run._cache.pop(("particles", ip), None)
    if not snaps:
        return None, ("no particle snapshot falls on a field-output step "
                      "(use step-based output intervals)")
    # nodes never in the MATCH layer: below the initial x_max - ds
    clean = win.x1 - ds - 5.0
    num = den = 0.0
    for s in snaps:
        s["bulk"] = (s["xn"] > s["xp"] + 10.0) & (s["xn"] < clean)
        num += np.sum(s["divE"][s["bulk"]] * s["frho"][s["bulk"]])
        den += np.sum(s["frho"][s["bulk"]] ** 2)
    if den == 0:
        return None, "no snapshot has bulk nodes clear of the piston and the MATCH layer"
    k = num / den

    def rms(a, m):  # rms of a on mask m (last axis)
        return np.sqrt(np.mean(a[..., m] ** 2)) if m.sum() > 10 else np.nan

    def rel(res, ref, m):  # rms of res over rms of ref, on mask m
        return rms(res, m) / rms(ref, m)

    tok = np.isfinite(r["xs"])
    for s in snaps:
        s["R"] = (s["divE"] - k * s["frho"]) / (k * ns)  # [e n_e0] per node
        s["near"] = s["xn"] < s["xp"] + 5.0
        s["clean"] = s["xp"] + 5.0 < clean  # near-piston nodes never in MATCH
        b = s["bulk"]
        s["bulk_rel"] = rel(s["R"], s["frho"] / ns, b)
        s["fluct"] = np.sqrt(np.mean((s["frho"][b] / ns) ** 2)) if b.sum() > 10 else np.nan
        rn = s["R"][s["near"]]
        s["near_max"], s["near_sum"] = np.abs(rn).max(), rn.sum() * s["dx"]
        # plasma that came in through x_max: lab x once inside the MATCH layer, now
        # more than 5 d_e clear of it (and of the piston)
        xmax = s["xmin"] + win.nx * s["dx"]

        def thru(x):
            return (x > s["xp"] + 5.0) & (x > win.x1 - ds) & (xmax - x > ds + 5.0)

        # The residual there is measured against the charge fluctuation of upstream
        # plasma that never crossed the layer, not of the same plasma: that plasma
        # screens a frozen residual with a static charge of its own. (The plasma
        # starts without charge fluctuations: the reference is taken from T_SEAM on.)
        xs = np.interp(s["t"] * meta["wci"], r["t"][tok], r["xs"][tok]) if tok.any() else np.inf

        def up(x):
            return (x > xs + SHOCK_CLEAR) & (x < clean)

        settled = s["t"] * meta["wci"] >= T_SEAM
        s["up_fluct"] = rms(s["frho"] / ns, up(s["xn"])) if settled else np.nan
        s["thru_abs"] = rms(s["R"], thru(s["xn"]))
        if "div2" in s:  # 2D, without the y-average: the k_y != 0 part
            R2 = (s.pop("div2") - k * s["a4"]) / (k * ns)
            a4 = s.pop("a4") / ns
            Rk, ak = R2 - R2.mean(axis=0), a4 - a4.mean(axis=0)
            inner = np.ones(len(s["xc"]), bool)
            inner[[0, -1]] = False  # div2 needs both neighbours
            s["bulk_rel_ky"] = rel(Rk, ak, inner & (s["xc"] > s["xp"] + 10.0) & (s["xc"] < clean))
            s["up_fluct_ky"] = rms(ak, inner & up(s["xc"])) if settled else np.nan
            s["thru_abs_ky"] = rms(Rk, inner & thru(s["xc"]))
    return dict(k=k, snaps=snaps, win=win), ""


def b_axes(meta):
    """(parallel, perpendicular) axes of B0 for theta_Bn = 90 (1 = x, 2 = y, 3 = z):
    Bphi = 0 puts B along z, Bphi = 90 along y."""
    return (2, (1, 3)) if abs(meta.get("bphi", 0.0) - 90.0) < 1e-6 else (3, (1, 2))


def boundary(run, meta, r):
    """One pass over the field snapshots at t >= T_SEAM.

    Seam: n_i, T_e (all, perpendicular, parallel), B_z, E_y against x - x_max,
    y- and time-averaged. Fluctuations: per field component and cell, the
    time average over the snapshots in which the cell is more than SHOCK_CLEAR
    ahead of the shock (x_shock(t) from r, the analyse_run result) of
    (F - <F>_y)^2 averaged over y (k_y != 0) and the time variance of <F>_y
    (k_y = 0), against the distance below x_max; and the y-spectra of each
    component in the regions() bands."""
    T0, ns = meta["Te"], 0.5  # fN_s are in units of n0 (both species: n0/2 each)
    par, perp = b_axes(meta)
    ds = meta["ds"]
    xi = np.arange(-SEAM_DE, 0.0 + 1e-9, 0.2)
    seam = {k: [] for k in ("ni", "Te", "Tperp", "Tpar", "Bz", "Ey")}
    names = ["X1"] + (["X2"] if run.dim >= 2 else []) + ["fN_1", "fN_2"] + \
        [f for f, _ in FIELDS] + [f"fV{c}_1" for c in (1, 2, 3)] + [f"fT{c}{c}_1" for c in (1, 2, 3)]
    tok = np.isfinite(r["xs"])
    acc, spec, series = None, None, []
    for i, t in enumerate(run.times()):
        if t * meta["wci"] < T_SEAM:
            continue
        for k0 in range(0, len(names), 10):  # bpls takes at most ~10 names per call
            run.raw("fields", i, names[k0:k0 + 10])
        x = run.grid(i)[0]
        nx, dx = len(x), x[1] - x[0]
        xmax = x[-1] + 0.5 * dx
        vals = dict(ni=sc.yavg(run.f(i, "fN_2")) / ns, Te=sc.temp_yavg(run, i, 1) / T0,
                    Tperp=sc.temp_yavg(run, i, 1, perp) / T0,
                    Tpar=sc.temp_yavg(run, i, 1, (par,)) / T0,
                    Bz=sc.yavg(run.f(i, "fB3")), Ey=sc.yavg(run.f(i, "fE2")))
        for key, v in vals.items():
            seam[key].append(np.interp(xmax + xi, x, v))
        # fluctuations, upstream of the shock only
        xs = np.interp(t * meta["wci"], r["t"][tok], r["xs"][tok]) if tok.any() else -np.inf
        up = x > xs + SHOCK_CLEAR
        if acc is None:
            dist = xmax - x  # distance below x_max (the same cells in every snapshot)
            band = {k: (dist > lo) & (dist < hi) for k, (lo, hi) in regions(ds).items()}
            acc = dict(n=np.zeros(nx), dist=dist)
            spec = {k: dict(n=0) for k in band}
        acc["n"] += up
        row = dict(t=t * meta["wci"])
        # downstream T_e: near the shock (10-40 d_e behind it, as T_e,d near) and all of it
        for key, m in (("Te_near", (x > xs - 40.0) & (x < xs - 10.0)),
                       ("Te_down", (x > run.piston_x(t) + 5.0) & (x < xs - 10.0))):
            if m.sum() > 5:
                row[key] = np.nanmean(vals["Te"][m])
        for f, _ in FIELDS:
            F = run.f(i, f)  # (ny, nx)
            F0 = F.mean(axis=0)
            dv = ((F - F0) ** 2).mean(axis=0)
            for k, v in (("s1", F0), ("s2", F0 ** 2), ("dv", dv)):
                acc.setdefault(f"{f}_{k}", np.zeros(nx))
                acc[f"{f}_{k}"] += np.where(up, v, 0.0)
            # power per k_y: |FFT_y|^2 / ny^2, both signs of k_y folded in, so
            # that the sum over k_y > 0 is the k_y != 0 energy
            p = np.abs(np.fft.rfft(F, axis=0)) ** 2 / F.shape[0] ** 2
            p[1:(F.shape[0] + 1) // 2] *= 2.0
            for k, m in band.items():
                sel = m & up
                if sel.sum() == m.sum() and m.any():  # the whole band is upstream
                    spec[k].setdefault(f, np.zeros(p.shape[0]))
                    spec[k][f] += p[:, sel].mean(axis=1)
                    row[f"{f}_{k}"] = dv[sel].mean()
        for k, m in band.items():
            if f"fE1_{k}" in row:
                spec[k]["n"] += 1
        series.append(row)
        run._cache.pop(("fields", i), None)
    ny = int(meta.get("ny", 1))
    fl = dict(dist=acc["dist"], n=acc["n"], series=series, ny=ny,
              ky=2 * np.pi * np.arange(ny // 2 + 1) / meta.get("Ly", 1.0))
    ok = acc["n"] > 0
    nn = np.where(ok, acc["n"], 1.0)
    for f, _ in FIELDS:
        m1 = acc[f"{f}_s1"] / nn
        fl[f"{f}_mean"] = np.where(ok, m1, np.nan)
        fl[f"{f}_k0"] = np.where(ok, np.maximum(acc[f"{f}_s2"] / nn - m1 ** 2, 0.0), np.nan)
        fl[f"{f}_ky"] = np.where(ok, acc[f"{f}_dv"] / nn, np.nan)
    fl["spec"] = {k: {f: v / s["n"] for f, v in s.items() if f != "n"} if s["n"] else {}
                  for k, s in spec.items()}
    fl["spec_n"] = {k: s["n"] for k, s in spec.items()}
    return dict(x=xi, fluct=fl, **{k: np.nanmean(np.array(v), axis=0) for k, v in seam.items()})


def band_mean(fl, key, lo, hi, min_n=5):
    """Mean of fl[key] over the cells lo < dist < hi with at least min_n snapshots."""
    m = (fl["dist"] > lo) & (fl["dist"] < hi) & (fl["n"] >= min_n)
    return np.nanmean(fl[key][m]) if m.any() else np.nan


def shock_rows(ref, r):
    rows = []
    for key, label, tol, kind in sc.CRITERIA:
        v, v0 = r.get(key, np.nan), ref.get(key, np.nan)
        if not (np.isfinite(v0) and v0):
            continue  # nothing to compare with
        if not np.isfinite(v):
            rows.append((label, f"{v0:.4g}", "n/a", "", "✗"))
            continue
        dev = v / v0 - 1.0
        bad = dev > tol if kind == "upper" else abs(dev) > tol
        rows.append((label, f"{v0:.4g}", f"{v:.4g}", f"{100 * dev:+.1f}%", "✗" if bad else ""))
    dxs = sc.position_mismatch(r, ref)
    ok = np.isfinite(dxs) and dxs <= 1.0
    rows.append(("mean abs Δx_shock [d_e]", "", f"{dxs:.2f}", "", "" if ok else "✗"))
    eps = sc.history_mismatch(r, ref)
    ok = np.isfinite(eps) and eps <= sc.EPS_MAX
    rows.append(("B_max(t) mismatch ε", "", f"{eps:.2f}", "", "" if ok else "✗"))
    if np.isfinite(r.get("Te_up", np.nan)):
        rows.append(("T_e upstream / T0", f"{ref['Te_up']:.3f}", f"{r['Te_up']:.3f}",
                     f"{100 * (r['Te_up'] / ref['Te_up'] - 1):+.1f}%", ""))
    return rows


def fluct_lines(ref_b, b, meta):
    """Table of the fluctuation energies per band, relative to REF's far band."""
    fr, fw = ref_b["fluct"], b["fluct"]
    regs = regions(meta["ds"])
    parts = (("ky", "k_y ≠ 0"), ("k0", "k_y = 0")) if fw["ny"] > 1 else (("k0", "k_y = 0"),)
    lines = [f"Field fluctuations, upstream only (> {SHOCK_CLEAR:g} d_e ahead of the shock), "
             f"t ≥ {T_SEAM:g}/Ω_ci. Bands below x_max: " +
             ", ".join(f"{k} {lo:g}-{hi:g} d_e" for k, (lo, hi) in regs.items()) +
             ". Each cell is averaged over the snapshots in which it is upstream. "
             "Energies relative to the fixed box's far band:", "",
             "| field | part | fixed far (abs.) | fixed front | fixed layer | "
             "window far | window front | window layer |", "|---|---|---|---|---|---|---|---|"]
    for f, lab in FIELDS:
        for p, plab in parts:
            if (f, p) == ("fB1", "k0"):
                continue  # div B = 0: the y-mean of B_x is constant
            key = f"{f}_{p}"
            e0 = band_mean(fr, key, *regs["far"])
            vals = [band_mean(fr, key, *regs["front"]), band_mean(fr, key, *regs["layer"]),
                    band_mean(fw, key, *regs["far"]), band_mean(fw, key, *regs["front"]),
                    band_mean(fw, key, *regs["layer"])]
            lines.append(f"| {lab} | {plab} | {e0:.2e} | " +
                         " | ".join(f"{v / e0:.2f}" if np.isfinite(v) and e0 > 0 else "n/a"
                                    for v in vals) + " |")
    return lines


def trend_lines(ref_b, b):
    """k_y != 0 energies at the snapshots both runs have, from the per-snapshot
    band means: front/far in each run (a pile-up in front of the layer) and the
    front band late against early (a build-up in time). The per-cell averages of
    fluct_lines mix times: in a window run the far band is upstream only early on."""
    fr, fw = ref_b["fluct"], b["fluct"]
    if fw["ny"] <= 1:
        return []
    ref_rows = {round(s["t"], 6): s for s in fr["series"]}
    pairs = [(ref_rows[round(s["t"], 6)], s) for s in fw["series"] if round(s["t"], 6) in ref_rows]
    sp = [p for p in pairs if all(f"fE1_{k}" in s for s in p for k in ("front", "far"))]
    fp = [p for p in pairs if all("fE1_front" in s for s in p)]
    n3 = len(fp) // 3
    early, late = fp[:n3], fp[len(fp) - n3:]

    def mean(rows, j, key):
        return np.mean([p[j][key] for p in rows]) if rows else np.nan

    def span(rows):
        return f"{rows[0][0]['t']:.1f}-{rows[-1][0]['t']:.1f}" if rows else "none"

    lines = ["k_y ≠ 0 energy at the snapshots of both runs. front/far: the "
             f"{len(sp)} snapshots in which both bands are upstream in both runs "
             f"(t = {span(sp)}/Ω_ci). late/early: the front band over the last and first "
             f"third of the {len(fp)} snapshots in which it is upstream in both runs "
             f"(t = {span(late)} against {span(early)}/Ω_ci):", "",
             "| field | front/far, fixed | front/far, window | late/early, fixed | late/early, window |",
             "|---|---|---|---|---|"]
    for f, lab in FIELDS:
        vals = [mean(sp, j, f"{f}_front") / mean(sp, j, f"{f}_far") for j in (0, 1)] + \
               [mean(late, j, f"{f}_front") / mean(early, j, f"{f}_front") for j in (0, 1)]
        lines.append(f"| {lab} | " + " | ".join(f"{v:.2f}" if np.isfinite(v) else "n/a"
                                                for v in vals) + " |")
    return lines


def te_lines(ref_b, b, r, w, meta):
    """Downstream T_e against time, RUN against REF, each averaged over its own
    snapshots in bins of 1/Omega_ci (the two may have different output steps).
    The averages of shock_rows hide a change late in the run: a window's shock
    reaches plasma that came in through x_max (lab x > x_max(0) - ds) part-way
    through."""
    sr, sw = ref_b["fluct"]["series"], b["fluct"]["series"]
    if not sr or not sw:
        return []
    tok = np.isfinite(r["xs"])
    reach = r["t"][tok][r["xs"][tok] > w.x1 - meta["ds"]] if w.on else []
    t_x = reach[0] if len(reach) else np.nan
    tmax = min(sr[-1]["t"], sw[-1]["t"])
    edges = np.arange(np.floor(min(sr[0]["t"], sw[0]["t"])), np.ceil(tmax) + 1e-9, 1.0)
    lines = ["Downstream T_e / T0 against time, each run averaged over its snapshots in each bin "
             "(near: 10-40 d_e behind the shock, as T_e,d near; all: from 5 d_e ahead of the "
             "piston to 10 d_e behind the shock)" +
             (f". The window's shock reaches plasma that came in through x_max "
              f"(lab x > {w.x1 - meta['ds']:g} d_e) at t = {t_x:.1f}/Ω_ci (*)" if np.isfinite(t_x) else "") +
             ":", "",
             "| t [1/Ω_ci] | near, fixed | near, window | deviation | all, fixed | all, window | deviation |",
             "|---|---|---|---|---|---|---|"]
    for lo, hi in zip(edges[:-1], edges[1:]):
        cells = []
        for key in ("Te_near", "Te_down"):
            a_, b_ = (np.mean(v) if v else np.nan for v in
                      ([s[key] for s in ser if lo <= s["t"] < hi and key in s] for ser in (sr, sw)))
            cells += [f"{a_:.3f}", f"{b_:.3f}", f"{100 * (b_ / a_ - 1):+.1f}%"] \
                if np.isfinite(a_) and np.isfinite(b_) else ["–"] * 3
        mark = " (*)" if lo <= t_x < hi else ""
        lines.append(f"| {lo:g}-{hi:g}{mark} | " + " | ".join(cells) + " |")
    return lines


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("ref", help="fixed-box run folder (with meta.json)")
    p.add_argument("runs", nargs="+", help="window run folders (with meta.json)")
    p.add_argument("--order", type=int, default=None,
                   help="particle shape: 1 (zigzag), 2 or 3 (default: from meta.json 'kind')")
    p.add_argument("--tavg", type=float, default=3.0, help="shock averages over t >= tavg [1/Omega_ci]")
    p.add_argument("--prof-de", type=float, default=150.0)
    p.add_argument("--out", default=None)
    a = p.parse_args()
    out = a.out or os.path.dirname(os.path.abspath(a.runs[0]))
    bkey = (CACHE_VERSION, T_SEAM, SEAM_DE, SHOCK_CLEAR, a.tavg, a.prof_de)

    ref = sc.derive(sc.load(a.ref, a))
    ref_meta = json.load(open(os.path.join(a.ref, "meta.json")))
    ref_run = sc.open_run(os.path.join(a.ref, ref_meta["tag"]))
    ref_b = cached(a.ref, "boundary", bkey, lambda: boundary(ref_run, ref_meta, ref))
    lines = [f"# Moving-window check (fixed box: {ref['tag']})", ""]
    figdata = []
    for d in a.runs:
        r = sc.load(d, a)
        if r is None:
            continue
        r = sc.derive(r)
        meta = json.load(open(os.path.join(d, "meta.json")))
        run = sc.open_run(os.path.join(d, meta["tag"]))
        order = a.order or ORDER[meta["kind"]]
        w = Window(run, order)
        g, why = cached(d, "gauss", (CACHE_VERSION, order), lambda: gauss(run, meta, order, r))
        sm = cached(d, "boundary", bkey, lambda: boundary(run, meta, r))
        dims = f"{meta['Lx']:g} x {meta['Ly']:g} d_e, " if meta.get("dim", 1) >= 2 else ""
        lines += [f"## {meta['tag']}: {dims}S{order} shape, window_lag = {w.lag} cells, "
                  f"shift = {w.ghosts} cells, {w.filters} filter passes", ""]
        lines += ["Shock (t ≥ %g/Ω_ci) against the fixed box:" % a.tavg, "",
                  "| quantity | fixed box | window | deviation | |", "|---|---|---|---|---|"]
        lines += ["| " + " | ".join(row) + " |" for row in shock_rows(ref, r)]
        if g is not None:
            left_out = pairs_left_out(run)
            if left_out is None:
                lines += ["", "Particle number: not checked, the .info file lacks lines with the pairs "
                          "left out (restart)."]
            else:
                left = [left_out(s["t"]) for s in g["snaps"]]
                bad = [(s["t"] * meta["wci"], s["npart"], s["expect"] - n) for s, n in zip(g["snaps"], left)
                       if s["npart"] != (s["expect"] - n,) * 2]
                lines += ["", f"Particle number: {len(g['snaps']) - len(bad)} of {len(g['snaps'])} "
                          "snapshots hold exactly the swept-up plasma (per species: "
                          "n_s0 × (box + shifted cells))" +
                          (f", minus the {left[-1]} pairs left out for stopped ions" if any(left) else "") + "."]
                lines += [f"  t = {t:.2f}: e-/i+ = {n[0]}/{n[1]}, expected {e}" for t, n, e in bad]
        else:
            lines += ["", f"Particle number and Gauss's law: not checked, {why}."]
        ins = (sm["x"] > -SEAM_DE) & (sm["x"] < -meta["ds"])
        lay = sm["x"] >= -meta["ds"]
        keys = ("ni", "Te", "Tperp", "Tpar", "Bz", "Ey")
        lines += ["", f"Seam at x_max (t ≥ {T_SEAM:g}/Ω_ci; n_i/n_i0, T_e/T0 all, ⊥ and ∥ to B, "
                  "B_z/B0, E_y/B0):", "",
                  "| region | n_i | T_e | T_e⊥ | T_e∥ | B_z | E_y |", "|---|---|---|---|---|---|---|"]
        for lab, b_ in ((f"window, {SEAM_DE:g} to {meta['ds']:g} d_e below x_max", (sm, ins)),
                        (f"window, MATCH / refresh layer (last {meta['ds']:g} d_e)", (sm, lay)),
                        (f"fixed box, {SEAM_DE:g} to {meta['ds']:g} d_e below x_max",
                         (ref_b, (ref_b["x"] > -SEAM_DE) & (ref_b["x"] < -ref_meta["ds"])))):
            s_, m = b_
            lines.append(f"| {lab} | " + " | ".join(
                f"{s_[k][m].mean():.3f} ({s_[k][m].min():.3f}…{s_[k][m].max():.3f})" for k in keys) + " |")
        lines += [""] + fluct_lines(ref_b, sm, meta)
        tl = trend_lines(ref_b, sm)
        if tl:
            lines += [""] + tl
        lines += [""] + te_lines(ref_b, sm, r, w, meta)
        if g is not None:
            two = meta.get("dim", 1) >= 2
            fluct = np.nanmean([s["fluct"] for s in g["snaps"]])

            def fmt(v, spec):
                return format(v, spec) if np.isfinite(v) else "–"

            def level(key):  # mean over the snapshots that have it
                v = [s[key] for s in g["snaps"] if np.isfinite(s.get(key, np.nan))]
                return float(np.mean(v)) if v else np.nan

            up, up_ky = level("up_fluct"), level("up_fluct_ky")
            lines += ["", "Gauss's law, R = (div E − k F^N ρ) / (k n_e0) per node "
                      f"(k = {g['k']:.4g} fitted in the bulk; thermal charge fluctuation of "
                      f"F^N ρ ~{fluct:.2g} n_e0" + ("; y-averaged" if two else "") + "). Bulk: nodes "
                      "never in the MATCH layer. From x_max: the plasma that came in through x_max, "
                      "more than 5 d_e clear of the layer, against the charge fluctuation of upstream "
                      f"plasma that never crossed it (rms F^N ρ = {fmt(up, '.2g')} n_e0" +
                      (f"; per cell, k_y ≠ 0: {fmt(up_ky, '.2g')} n_e0" if two else "") + ")" +
                      ("; k_y ≠ 0: the same without the y-average, per cell (see check 4)" if two else "") +
                      ":", "",
                      "| t [1/Ω_ci] | x_p − x_min [cells] | bulk rms R / rms ρ | "
                      "max abs R near piston | net R near piston [n_e0 d_e] | "
                      "from x_max rms R / upstream ρ |" +
                      (" bulk, k_y ≠ 0 | from x_max, k_y ≠ 0 |" if two else ""),
                      "|---|---|---|---|---|---|" + ("---|---|" if two else "")]
            for s in g["snaps"]:
                note = "" if s["clean"] else " (nodes were in the MATCH layer)"
                row = (f"| {s['t'] * meta['wci']:.2f} | {(s['xp'] - s['xmin']) / s['dx']:.1f} | "
                       f"{fmt(s['bulk_rel'], '.1e')} | {s['near_max']:.1e} | {s['near_sum']:+.1e}{note} | "
                       f"{fmt(s['thru_abs'] / up, '.2f')} |")
                if two:
                    row += f" {fmt(s['bulk_rel_ky'], '.1e')} | {fmt(s['thru_abs_ky'] / up_ky, '.2f')} |"
                lines.append(row)
        lines.append("")
        figdata.append((meta["tag"], w, r, g, sm, meta))

    text = "\n".join(lines)
    print(text)
    with open(os.path.join(out, "window_check.md"), "w") as f:
        f.write(text + "\n")
    plot(ref, figdata, os.path.join(out, "window_check.png"))
    if figdata and any(fd[5].get("dim", 1) >= 2 for fd in figdata):
        plot_fluct(ref_b, ref_meta, figdata, os.path.join(out, "window_fluct.png"))


def plot(ref, figdata, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 2, figsize=(11, 7.5))
    for j, (tag, w, r, g, sm, meta) in enumerate(figdata):
        lab, c = f"{tag} (lag {w.lag})", f"C{j}"
        dxs = sc.on_base(r, ref, "xs") - ref["xs"]
        ax[0, 0].plot(ref["t"], dxs, color=c, label=lab)
        clean = [s for s in g["snaps"] if s["clean"]] if g is not None else []
        if clean:
            t = np.array([s["t"] * meta["wci"] for s in g["snaps"]])
            cl = np.array([s["clean"] for s in g["snaps"]])
            nm = np.array([s["near_max"] for s in g["snaps"]])
            ax[0, 1].semilogy(t[cl], nm[cl], "o-", color=c, label=f"{lab}: near piston")
            ax[0, 1].semilogy(t, [s["bulk_rel"] * s["fluct"] for s in g["snaps"]], "--",
                              color=c, label=f"{lab}: bulk rms")
            s = clean[-1]
            sel = s["xn"] < s["xp"] + 15.0
            ax[1, 0].plot((s["xn"][sel] - s["xp"]) / s["dx"], s["R"][sel], ".-", color=c,
                          label=f"{lab}, t = {s['t'] * meta['wci']:.1f}/Ω_ci")
            ax[1, 0].axvline((s["xmin"] - s["xp"]) / s["dx"], color=c, ls=":", lw=1)
        for key, ls in (("ni", "-"), ("Te", "--"), ("Bz", ":")):
            ax[1, 1].plot(sm["x"], sm[key], ls, color=c,
                          label=f"{lab}: " + {"ni": "n_i/n_i0", "Te": "T_e/T0", "Bz": "B_z/B0"}[key])
    ax[0, 0].axhline(0, color="k", lw=0.5)
    ax[0, 0].set(xlabel="t [1/Ω_ci]", ylabel="x_shock(window) − x_shock(fixed) [d_e]",
                 title="shock position")
    ax[0, 1].set(xlabel="t [1/Ω_ci]", ylabel="|R| [e n_e0]", title="Gauss residual")
    ax[1, 0].axhline(0, color="k", lw=0.5)
    ax[1, 0].set(xlabel="(x − x_p) [cells] (dotted: window edge)", ylabel="R [e n_e0]",
                 title="Gauss residual at the piston (last clean snapshot)")
    ax[1, 1].axvspan(-figdata[0][5]["ds"], 0, color="0.9")
    ax[1, 1].set(xlabel="x − x_max [d_e] (grey: MATCH / refresh layer)", ylabel="time average",
                 title=f"seam at x_max (t ≥ {T_SEAM:g}/Ω_ci)")
    for a_ in ax.flat:
        a_.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    print(f"wrote {path}")


def plot_fluct(ref_b, ref_meta, figdata, path):
    """Fluctuation energy of each component against x - x_max (upstream only),
    and the y-spectra of E_x and B_z in front of the layer."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 4, figsize=(17, 7.5))
    panels = [ax[0, 0], ax[0, 1], ax[0, 2], ax[1, 0], ax[1, 1], ax[1, 2]]
    curves = [(f"fixed box ({ref_meta['tag']})", "0.4", ref_b["fluct"], ref_meta)] + \
        [(f"{tag} (lag {w.lag})", f"C{j}", sm["fluct"], meta)
         for j, (tag, w, r, g, sm, meta) in enumerate(figdata)]
    ds = figdata[0][5]["ds"]
    for (f, lab), a_ in zip(FIELDS, panels):
        for name, c, fl, meta in curves:
            m = fl["n"] >= 5
            xr = -fl["dist"][m]
            if fl["ny"] > 1:
                a_.semilogy(xr, fl[f"{f}_ky"][m], "-", color=c, lw=1, label=f"{name}: k_y ≠ 0")
            if f != "fB1":  # div B = 0: the y-mean of B_x is constant
                a_.semilogy(xr, fl[f"{f}_k0"][m], ":", color=c, lw=1, label=f"{name}: k_y = 0")
        a_.axvspan(-ds, 0, color="0.92")
        a_.set(xlabel="x − x_max [d_e] (grey: MATCH layer)", ylabel="energy [B0²]",
               title=f"{lab} fluctuations (upstream, t ≥ {T_SEAM:g}/Ω_ci)", xlim=(-200, 0))
    for (f, lab), a_ in zip((("fE1", "E_x"), ("fB3", "B_z")), (ax[0, 3], ax[1, 3])):
        for name, c, fl, meta in curves:
            for reg, ls in (("front", "-"), ("far", "--"), ("layer", ":")):
                s = fl["spec"].get(reg, {})
                if f in s and fl["ny"] > 1:
                    a_.semilogy(fl["ky"][1:], s[f][1:], ls, color=c, lw=1,
                                label=f"{name}: {reg} ({fl['spec_n'][reg]} snapshots)")
        a_.set(xlabel="k_y d_e", ylabel="energy per k_y [B0²]", title=f"{lab}: y-spectrum by band")
    for a_ in ax.flat:
        a_.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
