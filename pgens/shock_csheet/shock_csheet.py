#!/usr/bin/env python3
"""
Analyse shock_csheet runs (Harris sheets and a piston-driven shock).

    python shock_csheet.py equilibrium OUTDIR [--control OUTDIR] [--out DIR]
    python shock_csheet.py shock       OUTDIR [--control OUTDIR] [--out DIR]
    python shock_csheet.py tearing     OUTDIR [--control OUTDIR] [--out DIR]
    python shock_csheet.py crossing    OUTDIR [--control OUTDIR] [--out DIR]

OUTDIR is the simulation output folder (holding fields/ and <name>.info), as for
shock_piston.py, whose reader and quantities are used here; its commands (snap,
xt, and phase if the run wrote particles) work on these runs too, but its `shock`
knows nothing of the sheet. --control is the same run without the sheet
(csheet_geometry = "none"), or for `tearing` the same sheet without the piston.

equilibrium  A run without the piston. At the start: do the loaded particles
             carry the current of the field (Ampere's law) and is the total
             pressure uniform, as derived in pgen.hpp? Then: position, width,
             density, current and temperatures of the sheet against time, and
             the plasma far from it. Tilted sheets: along their normal, averaged
             over both.
shock        A run with the piston. Shock position and speed, compression on
             each side of the swept-up sheet, and the field null (position,
             width, density, temperatures, current). With particle output: the
             ions reflected ahead of the front (phase.png). With all particles
             (stride 1): particle number and Gauss's law near the piston and at
             the x_max edge (from shock_piston's window_check.py).
             Tilted sheets: speed and shape of the front, the plasma behind it, the
             sheets ahead of it (as loaded, and those that came in at x_max) and
             the particle number. The same for a run without sheets, except for the sheets.
tearing      A 2D run. The flux function A_z along the null line of the sheet
             (O-points against X-points: the reconnected flux), its modes and
             their growth, and maps of density and current with field lines.
             Tilted sheets: each along its own null line, ahead of the front and
             behind it, and by the time since the front passed. They cannot tear if the
             field in the plane does not reverse (setup.clock = 90): then the flux of
             B_z that they lose.
crossing     A run with the piston and tilted sheets. The points where the null line
             of each sheet meets the front, and averages over time around them: the
             plasma, the place of the front and the energetic ions. With ions that
             are followed by number (see acceleration.py of shock_piston): where
             along the front they first meet it, and how many of them leave it
             upstream again, once or more often, and reach 10 E_p.

With setup.clock the two sheets of a pair are no mirror images of each other: `shock` and
`crossing` then give each on its own.

Each command prints its tables and writes them to <command>.md, with the figure
<command>.png, in --out (default: the folder above OUTDIR). The reduced data stay
above OUTDIR in profiles.pkl, ridge.pkl, front.pkl and crossing.pkl, until the output
changes.

2D runs of a facing sheet are analysed through y-averages. The shock is the
rightmost x where the smoothed ion density exceeds twice the local upstream
density n0 + n_cs sech^2((x - x_cs) / L), so that the sheet itself (2 n0 at its
centre) does not count as a shock. With tilted sheets every row of cells along x
has its own front, against the density loaded there.
"""

import argparse
import math
import multiprocessing as mp
import os
import pickle
import re
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "shock_piston"))
import shock_piston as sp  # noqa: E402

VERSION = 13  # of the cached data (load)
ISLAND = 0.3  # [B0 d_e] islands with less flux count as noise (a sheet at rest has ~0.1 at ppc0 = 16)


INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"  # series, in this order
TIMES = ("#84b9f3", "#519ced", "#1b64be", "#0e3d7e")  # early -> late
REF = dict(color=INK2, ls=(0, (6, 4)), lw=1.2)  # reference lines


def style():
    """matplotlib with this script's look; returns pyplot."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.size": 9, "text.color": INK, "axes.labelcolor": INK2, "axes.titlecolor": INK,
        "axes.titlesize": 10, "axes.titlelocation": "left", "axes.edgecolor": AXIS,
        "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "axes.axisbelow": True,
        "xtick.color": AXIS, "ytick.color": AXIS, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
        "lines.linewidth": 1.4, "lines.solid_capstyle": "round", "legend.frameon": False,
        "legend.fontsize": 8, "legend.labelcolor": INK2, "figure.facecolor": "white"})
    return plt


def cmap(kind):
    from matplotlib.colors import LinearSegmentedColormap as C

    return C.from_list(kind, {
        "blue": ("#f2f8ff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"),
        "orange": ("#fff6f0", "#fcd9c4", "#f8a878", "#f47230", "#b34a12", "#652706"),
        "diverging": ("#0e3d7e", "#338ced", "#9dc8f7", "#efefef", "#f5a3a3", "#ec4647", "#8a1717"),
    }[kind])


def fit(f, x, y, p0):
    """Least squares y = f(x, *p) from p0 (Levenberg-Marquardt, numerical
    derivatives; scipy is not needed). NaNs if it does not converge."""
    p, lam = np.array(p0, float), 1e-3
    r = y - f(x, *p)
    if not np.all(np.isfinite(r)):
        return np.full(len(p), np.nan)
    for _ in range(200):
        h = 1e-5 * np.maximum(np.abs(p), 1e-2)
        J = np.array([(f(x, *(p + h * e)) - f(x, *(p - h * e))) / (2 * hh)
                      for e, hh in zip(np.eye(len(p)), h)]).T
        A, g = J.T @ J, J.T @ r
        try:
            step = np.linalg.solve(A + lam * np.diag(np.diag(A) + 1e-300), g)
        except np.linalg.LinAlgError:
            return np.full(len(p), np.nan)
        rn = y - f(x, *(p + step))
        if np.sum(rn ** 2) < np.sum(r ** 2):
            done = np.all(np.abs(step) < 1e-7 * np.maximum(np.abs(p), 1e-2))
            p, r, lam = p + step, rn, lam / 5
            if done:
                return p
        else:
            lam *= 5
            if lam > 1e12:  # no step lowers the residual any more: the minimum
                return p
    return np.full(len(p), np.nan)


class Run(sp.Run):
    def _as2d(self, arr, i):
        """The reader tells x from y by the shape of the array; for a square grid
        take the order stored in the file (LayoutRight: x first)."""
        arr = np.squeeze(arr)
        if arr.ndim == 2 and arr.shape[0] == arr.shape[1] and self.a("LayoutRight", 0):
            return arr.T
        return super()._as2d(arr, i)

    def f(self, i, var):
        """As in shock_piston.py. The normal output has E and B at the cell centres;
        that of output.debug.as_is = true has them where they are on the grid and, in
        the plane, divided by the cell size."""
        v = super().f(i, var)
        along = {"fB1": "x", "fB2": "y", "fE1": "y", "fE2": "x", "fE3": "xy"}.get(var)
        if along is None or self.dim != 2 or not int(self.a("output.debug.as_is", 0)):
            return v
        if var[-1] != "3":
            v = v * (self.x1_0 - self.x0) / int(np.ravel(self.attrs["grid.resolution"])[0])
        if "x" in along:
            v = 0.5 * (v + np.concatenate([v[:, 1:], v[:, -1:]], axis=1))
        return 0.5 * (v + np.roll(v, -1, axis=0)) if "y" in along else v

    @property
    def piston(self):
        return bool(self.a("setup.piston", True))

    @property
    def periodic_x(self):
        return "periodic" in str(np.ravel(self.attrs.get("grid.boundaries.fields", ""))[0]).lower()

    def piston_x(self, t):
        """Position of the piston at time t; -inf in a run without one."""
        return super().piston_x(t) if self.piston else -np.inf


class Sheet:
    """The Harris sheets of a run: input values and the relations in pgen.hpp. The
    profiles of tilted sheets are along their normal, with the sheet at x = 0.
    tilt: for a run without sheets, where sheets with that tilt would be."""

    def __init__(self, run, tilt=None):
        kind = str(run.a("setup.csheet_geometry", "facing"))
        # a run of shock_piston has neither key
        self.on = kind == "tilted" or (kind == "facing" and run.a("setup.x_cs") is not None)
        self.tilted = kind == "tilted" or tilt is not None
        x_cs = float(run.a("setup.x_cs", 0.0))
        self.x = (0.0 if self.tilted else x_cs) if self.on else np.nan
        self.L = float(run.a("setup.L", run.di))
        self.n = float(run.a("setup.n_cs", 1.0)) if self.on else 0.0
        self.sign = -1.0 if float(run.a("setup.Bphi", 0.0)) < 0 else 1.0
        self.B, self.theta = run.bmag, 90.0  # theta_Bn
        if self.tilted:
            self.tilt, self.shift = float(run.a("setup.tilt", tilt)), x_cs
            self.c, self.s = math.cos(math.radians(self.tilt)), math.sin(math.radians(self.tilt))
            y0, y1 = np.ravel(run.attrs["grid.extent"])[2:4]
            self.D = float(y1 - y0) * self.s / 2  # spacing along the normal
            self.clock, Bg = math.radians(float(run.a("setup.clock", 0.0))), float(run.a("setup.Bg", 0.0))
            self.mirrored = self.clock == 0  # the two sheets are mirror images of each other (z -> -z)
            # where u > 0 and p = +1, and on the other side of a sheet
            self.theta, self.theta_ = (
                math.degrees(math.acos(self.s * abs(Bg * math.sin(self.clock) - side * self.B * math.cos(self.clock))
                                       / math.hypot(self.B, Bg))) for side in (1, -1))
            # B_z = p rev_z tanh(u / L) + guide_z, and along the sheets in the plane p rev tanh(u / L) - lean,
            # which is 0 at u = p null [B0, d_e]
            self.rev_z, self.guide_z = self.B * math.sin(self.clock), Bg * math.cos(self.clock)
            self.rev, self.lean = self.B * math.cos(self.clock), Bg * math.sin(self.clock)
            reverses = max(abs(self.lean), 0.01 * self.B) < self.rev * math.tanh(0.5 * self.D / self.L)
            self.null = self.L * math.atanh(self.lean / self.rev) if reverses else math.nan
        self.sigma0 = (run.skindepth0 / run.larmor0) ** 2
        self.jfac = run.skindepth0 ** 2 / run.larmor0  # J [q0 n0 c] = jfac dB/dx
        if self.on:
            t_tot = run.bmag ** 2 * self.sigma0 / self.n
            r = run.temp_ratio
            self.T = {1: t_tot / (1 + r), 2: t_tot * r / (1 + r)}
            self.V = {s: q * 2 * self.T[s] * run.larmor0 / (run.bmag * self.L)
                      for s, q in ((1, -1.0), (2, 1.0))}

    def turned(self):
        """Lines for a report on a run with setup.clock."""
        if not self.tilted or not self.clock:
            return []
        other = f" where u > 0 and p = +1, {self.theta_:.1f}° on the other side of a sheet" if abs(self.theta - self.theta_) > 0.05 else ""
        return [f"Field and current are turned by setup.clock = {math.degrees(self.clock):g}° about the normal: θ_Bn = {self.theta:.1f}°{other}.", ""]

    def shape(self, x):
        return 1.0 / np.cosh((x - self.x) / self.L) ** 2 if self.on else np.zeros_like(x)

    def n_up(self, x):
        """Upstream density / n0 at x."""
        return 1.0 + self.n * self.shape(x)

    def nearest(self, x, y):
        """Tilted sheets: the distance u from the nearest one along the normal, and its
        polarity p = +-1 (NearestTilted in pgen.hpp)."""
        S = ((x - self.shift) * self.c + y * self.s) / self.D
        m = np.floor(S)
        return (S - m - 0.5) * self.D, 1.0 - 2.0 * np.mod(m, 2)

    def density(self, x, y):
        """Upstream density / n0 on the grid (ny, nx), for every geometry."""
        u = self.nearest(x[None, :], y[:, None])[0] if self.tilted else np.broadcast_to(x, (len(y), len(x)))
        return self.n_up(u)

    def depth(self, u):
        """Flux between the centre of a sheet and the distance u from it: B L ln cosh(u / L) [B0 d_e]."""
        return self.B * self.L * (np.logaddexp(u / self.L, -u / self.L) - math.log(2.0))

    def flux(self, x, y):
        """A_z of the loaded tilted sheets without its part lean S, of the field along them that does not reverse
        (S: distance along the normal). For clock = 0: 0 at the centres with p = +1 and -2 depth(D / 2) at the others."""
        u, p = self.nearest(x, y)
        return self.rev / self.B * (-p * self.depth(u) - np.where(p < 0, 2 * self.depth(self.D / 2), 0.0))

    def along_normal(self, x, y):
        return (x - self.shift) * self.c + y * self.s

    def at_null(self, k):
        """p A_z of the loaded sheet k (0, 1: p = +1, -1) where the field along it in the plane is 0."""
        p = 1 - 2 * k
        return (self.rev / self.B * (2 * k * self.depth(self.D / 2) - self.depth(self.null))
                + p * self.lean * ((k + 0.5) * self.D + p * self.null))


def moments(run, p, s, cells, n, nv, pt):
    """Adds density, bulk velocity and temperatures of species s to the profile p, from
    averages over `cells` cells of its density, flux and momentum flux (3 components
    each). Temperatures are corrected by N / (N - 1) for the N particles that their mean
    velocity was taken from."""
    m, good = run.species[s][1], n > 0.05 * run.n_s0
    inv = np.where(good, 1.0 / np.where(good, n, 1.0), np.nan)
    p[f"n{s}"] = n / run.n_s0
    count = np.maximum(p[f"n{s}"] * (0.5 * float(run.a("particles.ppc0")) * cells), 2.0)
    for a, v, t in zip("xyz", nv, pt):
        p[f"V{a}{s}"] = v * inv
        p[f"T{a}{s}"] = (t * inv - m * (v * inv) ** 2) * count / (count - 1.0)
    p[f"T{s}"] = (p[f"Tx{s}"] + p[f"Ty{s}"] + p[f"Tz{s}"]) / 3.0


def profiles(run, sh, i):
    """y-averaged profiles of snapshot i: densities (/ upstream), bulk velocities
    [c], temperatures T_xx, T_yy, T_zz [m_e c^2] of each species, fields [B0] and
    the current of the particles [q0 n0 c]."""
    names = [f"f{F}{c}" for F in "BE" for c in (1, 2, 3)]
    for s in (1, 2):
        names += [f"fN_{s}"] + [f"fV{c}_{s}" for c in (1, 2, 3)] + [f"fT{c}{c}_{s}" for c in (1, 2, 3)]
    for k in range(0, len(names), 10):  # bpls takes at most ~10 names per call
        run.raw("fields", i, names[k:k + 10])
    avg = lambda v: run.f(i, v).mean(axis=0)  # noqa: E731
    p = {"x": run.grid(i)[0], "t": run.times()[i] * run.wci}
    for F in "BE":
        for c, a in zip((1, 2, 3), "xyz"):
            p[f"{F}{a}"] = avg(f"f{F}{c}")
    for s in (1, 2):
        moments(run, p, s, run.f(i, "fN_1").shape[0], avg(f"fN_{s}"),
                [(run.f(i, f"fN_{s}") * run.f(i, f"fV{c}_{s}")).mean(axis=0) for c in (1, 2, 3)],
                [avg(f"fT{c}{c}_{s}") for c in (1, 2, 3)])
    p["Jz"] = run.n_s0 * (p["n2"] * p["Vz2"] - p["n1"] * p["Vz1"])
    p["Bt"] = np.hypot(p["By"], p["Bz"])
    return p


def normal_profiles(run, sh, i, cells=None):
    """As profiles(), for tilted sheets: averages over the cells (`cells`: a mask; default:
    all but those within 4 L of a wall) at the same distance x from the centre of the
    nearest sheet, where it was loaded.
    The axes are the normal (x), the direction of B beside a sheet with p = +1 (y) and that
    of its current (z), which setup.clock turns about the normal; for the sheets with p = -1
    they are turned around the normal by 180 deg, which makes the two alike (the guide field
    B_z keeps its sign). `each`: B_y, n_i and J_z for p = +1 and -1 on their own."""
    x, y = run.grid(i)[:2]
    u, p = sh.nearest(x[None, :], y[:, None])
    n_bins = round(sh.D / (x[1] - x[0]))
    k = np.minimum(((u / sh.D + 0.5) * n_bins).astype(int), n_bins - 1)
    if cells is None:
        cells = run.periodic_x | (np.minimum(x - x[0], x[-1] - x) > 4 * sh.L)
    cells = np.broadcast_to(cells, u.shape)

    def average(v, m=cells):
        return np.bincount(k[m], v[m], n_bins) / np.bincount(k[m], minlength=n_bins)

    cos, sin = math.cos(sh.clock), math.sin(sh.clock)

    def turned(v1, v2, v3):  # components along these axes, the last two for p = +1
        along = sh.c * v2 - sh.s * v1
        return sh.c * v1 + sh.s * v2, cos * along + sin * v3, cos * v3 - sin * along

    for s in (1, 2):  # bpls takes at most ~10 names per call
        run.raw("fields", i, [f"fN_{s}"] + [f"fV{c}_{s}" for c in (1, 2, 3)] + [f"fT{c}_{s}" for c in (11, 12, 22, 33)])
    bn, bt, bz = turned(*(run.f(i, f"fB{c}") for c in (1, 2, 3)))
    bt = p * bt
    q = {"x": ((np.arange(n_bins) + 0.5) / n_bins - 0.5) * sh.D, "t": run.times()[i] * run.wci,
         "Bx": average(bn), "By": average(bt), "Bz": average(bz), "Ex": average(run.f(i, "fE1"))}
    each = cells & (p > 0), cells & (p < 0)
    q["each"] = [dict(By=average(bt, m), n2=average(run.f(i, "fN_2"), m) / run.n_s0, Jz=0.0) for m in each]
    number = np.bincount(k[cells], minlength=n_bins)
    for s in (1, 2):
        n = run.f(i, f"fN_{s}")
        V = turned(*(run.f(i, f"fV{c}_{s}") for c in (1, 2, 3)))
        V = V[0], p * V[1], p * V[2]
        for o, m in zip(q["each"], each):
            o["Jz"] = o["Jz"] + (1.0 if s == 2 else -1.0) * average(n * V[2], m)
        xx, xy, yy, zz = (run.f(i, f"fT{c}_{s}") for c in (11, 12, 22, 33))
        nn = sh.c ** 2 * xx + 2 * sh.c * sh.s * xy + sh.s ** 2 * yy
        tt = xx + yy - nn
        if sh.clock:
            mixed = 2 * cos * sin * (sh.c * run.f(i, f"fT23_{s}") - sh.s * run.f(i, f"fT13_{s}"))
            tt, zz = cos ** 2 * tt + mixed + sin ** 2 * zz, sin ** 2 * tt - mixed + cos ** 2 * zz
        moments(run, q, s, number, average(n), [average(n * v) for v in V], [average(v) for v in (nn, tt, zz)])
    q["Jz"] = run.n_s0 * (q["n2"] * q["Vz2"] - q["n1"] * q["Vz1"])
    q["Bt"] = np.hypot(q["By"], q["Bz"])
    return q


_run, _tilt = None, None  # the run of a worker process


def _open(outdir, bpls, times, tilt):
    global _run, _tilt
    _run, _tilt = Run(outdir, bpls=bpls, units="ion"), tilt
    _run._times["fields"] = times


def _job(task):
    kind, i, *more = task
    sh = Sheet(_run, _tilt)
    out = {"profiles": normal_profiles if sh.tilted else profiles, "ridge": null_lines if sh.tilted else ridge,
           "front": shocked_plasma, "crossing": around_crossings}[kind](_run, sh, i, *more)
    _run._cache.pop(("fields", i), None)
    return out


def load(outdir, bpls=None, kind="profiles", tilt=None, points=None):
    """The run, its sheet and the reduced data of every snapshot, read with a few
    processes and kept in <kind>.pkl next to the output folder. For the kind "crossing":
    the crossing points of every snapshot and, for a run without sheets, their tilt."""
    run = Run(outdir, bpls=bpls, units="ion")
    files = run.files["fields"]
    cache = os.path.join(os.path.dirname(os.path.abspath(run.outdir)), f"{kind}.pkl")
    key = (VERSION, len(files), os.path.getmtime(files[-1])) + (tilt,) * (tilt is not None)
    if os.path.exists(cache):
        with open(cache, "rb") as f:
            k, data = pickle.load(f)
        if k == key:
            run._times["fields"] = np.array([p["t"] for p in data]) / run.wci
            return run, Sheet(run, tilt), data
    with mp.Pool(4, _open, (outdir, bpls, run.times(), tilt)) as pool:
        data = pool.map(_job, [(kind, i) + ((points[i],) if points is not None else ()) for i in range(len(files))], chunksize=2)
    try:
        with open(cache, "wb") as f:
            pickle.dump((key, data), f)
    except OSError:  # not writable: read everything again next time
        pass
    return run, Sheet(run, tilt), data


def table(head, rows):
    """Markdown table; "–" where there is nothing to measure (nan)."""
    return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + \
        ["| " + " | ".join("–" if re.search(r"\bnan\b", str(c)) else str(c) for c in r) + " |" for r in rows]


def write(out, name, lines):
    text = "\n".join(lines)
    print(text)
    path = os.path.join(out, f"{name}.md")
    with open(path, "w") as f:
        f.write(text + "\n")
    print(f"\nwrote {path}")


# --------------------------------------------------------------------------- #
#  Test 1: equilibrium                                                         #
# --------------------------------------------------------------------------- #


def fit_sheet(p, sh, bmag):
    """Fits of B_y = B tanh((x - x_c) / w) and n_i = b + A sech^2((x - x_n) / w_n)."""
    x = p["x"]
    m = np.abs(x - sh.x) < 8 * sh.L
    b, xc, w = fit(lambda x, b, c, w: b * np.tanh((x - c) / w), x[m], p["By"][m],
                   (sh.sign * bmag, sh.x, sh.L))
    nb, a, xn, wn = fit(lambda x, b, a, c, w: b + a / np.cosh((x - c) / w) ** 2, x[m], p["n2"][m],
                        (1.0, sh.n, xc, w))
    if not a > 0:  # not the sheet
        nb, a, xn, wn = np.full(4, np.nan)
    return dict(B=b, xc=xc, w=abs(w), nb=nb, A=a, xn=xn, wn=abs(wn))


def cmd_equilibrium(a):
    run, sh, P = load(a.outdir, a.bpls)
    if not sh.on:
        sys.exit("equilibrium: the run has no current sheet")
    x = P[0]["x"]
    dx = x[1] - x[0]
    t = np.array([p["t"] for p in P])
    # pressure along x [n0 m_e c^2]: both species plus the magnetic field
    for p in P:
        p["Pp"] = run.n_s0 * (p["n1"] * p["Tx1"] + p["n2"] * p["Tx2"])
        p["Pm"] = sh.sigma0 * (p["By"] ** 2 + p["Bz"] ** 2) / 2
    cen = np.abs(x - sh.x) < sh.L / 2
    far = (np.abs(x - sh.x) > 8 * sh.L) & (x > x[0] + 4 * sh.L) & (x < x[-1] - 4 * sh.L)
    far_text = "more than 8 L from the sheet and 4 L from the walls"
    if sh.tilted:
        far = np.abs(x) > min(8 * sh.L, 0.4 * sh.D)
        far_text = f"more than {min(8.0, 0.4 * sh.D / sh.L):g} L from the nearest sheet"
    side = {"left": far & (x < sh.x), "right": far & (x > sh.x)}

    def mean(key, t0, t1):  # time-averaged profile
        return np.mean([p[key] for p in P if t0 <= p["t"] <= t1], axis=0)

    start, end = (0.0, a.tavg), (t[-1] - a.tavg, t[-1])
    first = P[0]

    # --- the loaded state ---------------------------------------------------
    lines = [f"# Current-sheet equilibrium: {os.path.basename(run.outdir)}", "",
             f"{run.dim}D, L = {sh.L:g} d_e = {sh.L / run.di:g} d_i, n_cs = {sh.n:g} n0, Bg = {run.a('setup.Bg', 0.0):g} B0, "
             f"ppc0 = {run.a('particles.ppc0'):g}, runtime {t[-1]:.1f}/Ω_ci.", "",
             *([f"Two sheets tilted by {sh.tilt:g}°, D = {sh.D:.1f} d_e = {sh.D / sh.L:.1f} L apart. Averages over both, at the "
                "same distance from where each was loaded: x and y are the normal and the direction of B beside the sheet.", ""]
               if sh.tilted else []), *sh.turned(),
             "Harris relations of pgen.hpp: "
             f"T_e,cs = {sh.T[1]:.4g}, T_i,cs = {sh.T[2]:.4g} m_e c², "
             f"V_e = {sh.V[1]:+.4g}, V_i = {sh.V[2]:+.4g} c.", ""]
    s2 = sh.shape(x)
    ins = np.abs(x - sh.x) < 6 * sh.L

    def amp(y, unit=1.0):
        """Least-squares amplitude of y = A sech^2((x - x_cs) / L), with its error."""
        v = np.sum(y[ins] * s2[ins]) / np.sum(s2[ins] ** 2)
        return pm(v / unit, np.std(y[ins] - v * s2[ins]) / math.sqrt(np.sum(s2[ins] ** 2)) / unit)

    def pm(v, err):
        return f"{1e3 * v:.2f} ± {1e3 * err:.2f}"

    curl = sh.jfac * np.gradient(first["By"], dx)
    j0 = sh.sign * sh.jfac * run.bmag / sh.L
    rows = [("J_z peak from the field, (skindepth0²/larmor0) dB_y/dx [q0 n0 c]", f"{1e3 * j0:.2f}", amp(curl)),
            ("J_z peak carried by the particles, n_i V_i − n_e V_e", f"{1e3 * j0:.2f}", amp(first["Jz"]))]
    for s, nm in ((1, "electrons"), (2, "ions")):
        # n V_z of the whole species is that of its Harris part
        rows.append((f"drift of the Harris {nm} [c]", f"{1e3 * sh.sign * sh.V[s]:.2f}",
                     amp(first[f"n{s}"] * first[f"Vz{s}"], sh.n)))
    for s, nm in ((1, "e"), (2, "i")):
        # n T_xx less its value far away is the pressure of the Harris part
        pt = first[f"n{s}"] * first[f"Tx{s}"]
        rows.append((f"T_{nm} of the Harris population (along x) [m_e c²]", f"{1e3 * sh.T[s]:.2f}",
                     amp(pt - pt[far].mean(), sh.n)))
    ptot = first["Pp"] + first["Pm"]
    p0 = run.n_s0 * (run.T0(1) + run.T0(2)) + sh.sigma0 * (run.bmag ** 2 + run.a("setup.Bg", 0.0) ** 2) / 2
    rows += [(f"total pressure {lab} [n0 m_e c²]", f"{1e3 * p0:.3f}", pm(ptot[m].mean(), ptot[m].std() / math.sqrt(m.sum())))
             for lab, m in (("within L/2 of the centre", cen), ("far away", far))]
    lines += ["Loaded state (first snapshot) against the derivation, all in 1e-3 and with statistical errors; "
              "peak values are least-squares amplitudes of sech²((x − x_cs)/L):", ""]
    lines += table(("quantity", "derived", "loaded"), rows)

    if len(P) < 3:  # a run to check the loaded state only
        return write(a.out, "equilibrium", lines)

    # --- evolution ----------------------------------------------------------
    F = [fit_sheet(p, sh, run.bmag) for p in P]
    H = {k: np.array([f[k] for f in F]) for k in F[0]}
    H["Jz"] = np.array([sh.jfac * f["B"] / f["w"] for f in F])
    for s in (1, 2):
        for c in ("", "x", "y", "z"):
            H[f"T{c}{s}_cen"] = np.array([np.nanmean(p[f"T{c}{s}"][cen]) for p in P])
            H[f"T{c}{s}_far"] = np.array([np.nanmean(p[f"T{c}{s}"][far]) for p in P])
    H["ncen"] = np.array([p["n2"][cen].mean() for p in P])
    H["nfar"] = np.array([p["n2"][far].mean() for p in P])
    H["Pcen"] = np.array([(p["Pp"] + p["Pm"])[cen].mean() for p in P])
    H["Pfar"] = np.array([(p["Pp"] + p["Pm"])[far].mean() for p in P])
    H["Jtot"] = np.array([np.sum(p["Jz"][ins]) * dx for p in P])  # carried by the particles
    H["Btot"] = np.array([sh.jfac * (p["By"][side["right"]].mean() - p["By"][side["left"]].mean()) for p in P])

    def se(key):
        i0 = (t >= start[0]) & (t <= start[1])
        i1 = (t >= end[0]) & (t <= end[1])
        return H[key][i0].mean(), H[key][i1].mean(), H[key][t > start[1]].std()

    def row(lab, key, fmt, diff=False, unit=1.0):
        v0, v1, sd = (v / unit for v in se(key))
        ch = f"{v1 - v0:+.3f}" if diff else f"{100 * (v1 / v0 - 1):+.2f}%"
        return (lab, format(v0, fmt), format(v1, fmt), ch, f"{sd:.2g}")

    H["xc"] = H["xc"] - sh.x
    H["Jratio"], H["Pratio"] = H["Jtot"] / H["Btot"], H["Pcen"] / H["Pfar"]
    where = [("position x_c − x_cs of the field reversal [d_e]", "xc")]
    if sh.tilted:
        where = [(f"displacement of the sheet with p = {pol} along its normal [d_e]", f"xc{pol}") for pol in ("+1", "−1")]
        for (_, key), k in zip(where, (0, 1)):
            H[key] = np.array([fit_sheet(dict(p, **p["each"][k]), sh, run.bmag)["xc"] for p in P])
    rows = [*(row(*w, ".3f", True) for w in where),
            row("half-width of B_y (tanh fit) [d_e]", "w", ".3f"),
            row("half-width of n_i (sech² fit) [d_e]", "wn", ".3f"),
            row("B_y far from the sheet (tanh fit) [B0]", "B", ".4f"),
            row("n_i peak above the background (sech² fit) [n0]", "A", ".4f"),
            row("n_i background [n0]", "nb", ".4f"),
            row("J_z peak (B / half-width) [q0 n0 c]", "Jz", ".5f"),
            row("current of the particles across the sheet / that of the B_y jump", "Jratio", ".4f"),
            row("total pressure, centre / far", "Pratio", ".4f")]
    for s, nm in ((1, "e"), (2, "i")):
        rows += [row(f"T_{nm} at the centre [T0]", f"T{s}_cen", ".4f", unit=run.T0(s)),
                 row(f"T_{nm} far from the sheet [T0]", f"T{s}_far", ".4f", unit=run.T0(s))]
    lines += ["", f"Evolution: averages over the first and the last {a.tavg:g}/Ω_ci "
              f"(scatter: standard deviation of the snapshots after the first {a.tavg:g}/Ω_ci). "
              f"Centre: |x − x_cs| < L/2. Far: {far_text}.", ""]
    lines += table(("quantity", "start", "end", "change", "scatter"), rows)

    if a.control:
        crun, csh, C = load(a.control, a.bpls)
        if csh.tilted:
            sys.exit("equilibrium: --control takes a run without a sheet")
        cx = C[0]["x"]
        cf = (cx > cx[0] + 4 * sh.L) & (cx < cx[-1] - 4 * sh.L)
        ct = np.array([p["t"] for p in C])
        rows = []
        for s, nm in ((1, "e"), (2, "i")):
            v = np.array([np.nanmean(p[f"T{s}"][cf]) for p in C]) / crun.T0(s)
            v0, v1 = v[ct <= start[1]].mean(), v[ct >= ct[-1] - a.tavg].mean()
            rows.append((f"T_{nm} [T0]", f"{v0:.4f}", f"{v1:.4f}", f"{100 * (v1 / v0 - 1):+.2f}%"))
        lines += ["", f"Control without a sheet ({os.path.basename(crun.outdir)}), same regions of the box:", ""]
        lines += table(("quantity", "start", "end", "change"), rows)
    write(a.out, "equilibrium", lines)

    # --- figure -------------------------------------------------------------
    plt = style()
    fig, ax = plt.subplots(3, 3, figsize=(13.5, 10))
    X = (x - sh.x) / run.di
    tm = 0.5 * t[-1]
    spans = [(start, TIMES[0], f"0–{a.tavg:g}"), ((tm - a.tavg / 2, tm + a.tavg / 2), TIMES[1],
             f"{tm - a.tavg / 2:.1f}–{tm + a.tavg / 2:.1f}"), (end, TIMES[3], f"{end[0]:.1f}–{end[1]:.1f}")]
    z = np.abs(X) < 6
    th = np.tanh((x - sh.x) / sh.L)
    nh = sh.n * s2

    across = r"distance from the sheet along its normal $[d_i]$" if sh.tilted else r"$(x - x_{cs})/d_i$"

    def panel(axis, fn, title, theory):
        for (t0, t1), c, lab in spans:
            axis.plot(X[z], fn(t0, t1)[z], color=c, label=rf"$t\,\Omega_{{ci}}$ = {lab}")
        axis.plot(X[z], theory[z], label="derived", zorder=3, **REF)
        axis.set(xlabel=across, title=title)
        axis.legend()

    panel(ax[0, 0], lambda *w: mean("By", *w), r"$B_y/B_0$", sh.sign * run.bmag * th)
    panel(ax[0, 1], lambda *w: mean("n2", *w), r"Ion density $n_i/n_0$", 1 + nh)
    panel(ax[0, 2], lambda *w: 1e3 * sp.smooth(mean("Jz", *w), 5),
          r"$J_z$ carried by the particles $[10^{-3}\,q_0 n_0 c]$", 1e3 * j0 * s2)
    for k, s, nm in ((0, 1, "Electron"), (1, 2, "Ion")):
        panel(ax[1, k], lambda *w: sp.smooth(mean(f"Tx{s}", *w), 5) / run.T0(s),
              rf"{nm} temperature $T_{{xx}}/T_0$", (run.T0(s) + nh * sh.T[s]) / (1 + nh) / run.T0(s))
    nrun = min(len(t), max(1, round(a.tavg / (t[1] - t[0]))))

    def running(y):
        return np.convolve(y, np.ones(nrun), "same") / np.convolve(np.ones_like(y), np.ones(nrun), "same")

    axis, pb = ax[1, 2], 1e3 * sh.sigma0 * (run.bmag * th) ** 2 / 2
    for y, c, lab, th_ in ((mean("Pp", *end) + mean("Pm", *end), BLUE, "total", 0 * pb + 1e3 * p0),
                           (mean("Pp", *end), ORANGE, "plasma", 1e3 * p0 - pb),
                           (mean("Pm", *end), AQUA, "magnetic", pb)):
        axis.plot(X[z], 1e3 * sp.smooth(y, 5)[z], color=c, label=lab)
        axis.plot(X[z], th_[z], zorder=3, **REF)
    axis.set(xlabel=across, ylim=(0, 1.35e3 * p0),
             title=rf"Pressure at the end $[10^{{-3}}\,n_0 m_e c^2]$ (dashed: derived)")
    axis.legend(ncol=3, loc="upper center")
    for axis, title, curves in (
            (ax[2, 0], "Sheet position and width",
             ((H["w"] / sh.L, BLUE, "-", r"half-width of $B_y$ / $L$"),
              (H["wn"] / sh.L, ORANGE, "-", r"half-width of $n_i$ / $L$"),
              (1 + H["xc"] / sh.L, AQUA, "-", r"1 + displacement / $L$"))),
            (ax[2, 1], rf"Balance (running means over {a.tavg:g} $\Omega_{{ci}}^{{-1}}$)",
             ((running(H["Jratio"]), BLUE, "-", r"$\int J_z\,dx$ of the particles / $B_y$ jump"),
              (running(H["Pratio"]), ORANGE, "-", "total pressure, centre / far"),
              (running(H["ncen"]) / (1 + sh.n * s2[cen].mean()), AQUA, "-", "central density / derived"))),
            (ax[2, 2], r"Temperature / $T_0$ (trace / 3)",
             ((H["T1_cen"] / run.T0(1), BLUE, "-", "electrons, centre"),
              (H["T1_far"] / run.T0(1), BLUE, ":", "electrons, far"),
              (H["T2_cen"] / run.T0(2), ORANGE, "-", "ions, centre"),
              (H["T2_far"] / run.T0(2), ORANGE, ":", "ions, far")))):
        for y, c, ls, lab in curves:
            axis.plot(t, y, color=c, ls=ls, label=lab, lw=1.2)
        axis.set(xlabel=r"$t\ [\Omega_{ci}^{-1}]$", title=title)
        lo, hi = axis.get_ylim()
        axis.set_ylim(lo, hi + 0.35 * (hi - lo))
        axis.legend(ncol=2 if len(curves) > 3 else 1, loc="upper left")
    fig.tight_layout()
    path = os.path.join(a.out, "equilibrium.png")
    fig.savefig(path, dpi=130)
    print(f"wrote {path}")


# --------------------------------------------------------------------------- #
#  Test 2: the shock and the sheet                                             #
# --------------------------------------------------------------------------- #

SMOOTH_DE = 5.0   # [d_e] smoothing of n_i for the shock position (as shock_piston.py)
THRESHOLD = 2.0   # shock front: smoothed n_i / local upstream density
HARRIS_LINE = re.compile(r"Harris pairs at t = ([\d.]+): (\d+) (loaded|came in at x_max)(?: \(\d+ since t = ([\d.]+)\))?")
RELOAD_LINE = re.compile(r"reload region at t = ([\d.]+): (\d+) electrons and (\d+) ions taken out at x_max, (\d+) background and (\d+) Harris "
                         r"pairs loaded \([^)]*t = ([\d.]+)[^)]*\)")
MARGIN_DE = 10.0  # [d_e] averages stay this far from the piston and the shock


def half_width(x, by, x0, reach):
    """Half-width of the field reversal at x0 (by < 0 on its left): half the
    distance between the points where |B_y| reaches tanh(1) = 76% of the first
    maximum on either side. For a tanh that is its half-width; a split
    (bifurcated) current sheet has no useful slope at the null. For profiles
    averaged over time or y: in a single one, waves decide where the maximum is."""
    def edge(side):
        m = np.where((side * (x - x0) > 0) & (np.abs(x - x0) < reach))[0][::side]
        b = side * by[m]
        top = np.maximum.accumulate(b)
        drop = top - b > 0.15 * b.max()  # past the first maximum
        level = math.tanh(1.0) * top[np.argmax(drop) if drop.any() else -1]
        k = int(np.argmax(b >= level))
        if k == 0:
            return np.nan
        return x[m[k - 1]] + (level - b[k - 1]) / (b[k] - b[k - 1]) * (x[m[k]] - x[m[k - 1]])

    return 0.5 * (edge(1) - edge(-1))


def track(run, sh, P):
    """Positions of the piston, the shock and the field null against time [d_e]."""
    r = {k: np.full(len(P), np.nan) for k in ("t", "xp", "xs", "x0")}
    x0 = sh.x
    for i, p in enumerate(P):
        x = p["x"]
        dx = x[1] - x[0]
        r["t"][i], r["xp"][i] = p["t"], run.piston_x(p["t"] / run.wci)
        ratio = sp.smooth(p["n2"], max(1, round(SMOOTH_DE / dx))) / sh.n_up(x)
        above = np.where(ratio > THRESHOLD)[0]
        if len(above):
            r["xs"][i] = x[above[-1]]
        if not sh.on:
            continue
        by = sp.smooth(p["By"], max(1, round(1.0 / dx))) * sh.sign
        cross = np.where((by[:-1] < 0) & (by[1:] >= 0) & (x[:-1] > r["xp"][i] + 1.0))[0]
        if not len(cross):
            continue
        xc = x[cross] - by[cross] * dx / (by[cross + 1] - by[cross])
        r["x0"][i] = x0 = xc[np.argmin(np.abs(xc - x0))]  # the crossing nearest to the last one
    return r


def crossing(r, sh):
    """Times when the shock front enters and leaves the sheet (x_cs -+ 2 L)."""
    out = []
    for x in (sh.x - 2 * sh.L, sh.x + 2 * sh.L):
        i = np.where(r["xs"] > x)[0]
        if not len(i):
            sys.exit(f"the front is at x = {np.nanmax(r['xs']):.0f} d_e and has not crossed the sheet (x_cs + 2 L = "
                     f"{sh.x + 2 * sh.L:g} d_e); shock_piston.py's snap and xt show the run so far")
        out.append(r["t"][i[0]])
    return out


def around_null(P, r, idx, key, reach):
    """Mean profile of p[key] over the snapshots idx in the frame of the null:
    (x - x_null, profile), |x - x_null| <= reach."""
    dx = P[0]["x"][1] - P[0]["x"][0]
    xi = np.arange(-round(reach / dx), round(reach / dx) + 1) * dx
    return xi, np.mean([np.interp(xi, P[i]["x"] - r["x0"][i], P[i][key]) for i in idx if np.isfinite(r["x0"][i])], axis=0)


def region(p, lo, hi, key):
    m = (p["x"] > lo) & (p["x"] < hi)
    return np.nanmean(p[key][m]) if m.sum() > 5 else np.nan


def speed(r, t0, t1):
    """Shock speed from a linear fit over t0 <= t <= t1, its standard error [d_e
    Omega_ci] and the rms distance of the shock from the fit [d_e]. The distances
    are correlated over the reformation cycle; the error counts independent ones
    only (autocorrelation time summed up to its first zero)."""
    m = np.isfinite(r["xs"]) & (r["t"] >= t0) & (r["t"] <= t1)
    if m.sum() < 5:
        return np.nan, np.nan, np.nan
    t, x = r["t"][m], r["xs"][m]
    c = np.polyfit(t, x, 1)
    d = x - np.polyval(c, t)
    rho = np.correlate(d, d, "full")[len(d) - 1:] / np.sum(d ** 2)
    tau = 1.0 + 2.0 * rho[1:np.argmax(rho < 0)].sum()
    return c[0], d.std() / t.std() * math.sqrt(tau / len(d)), d.std()


def front_rows(run, sh, i):
    """The shock front in every row of cells along x (nan: none): the last x where n_i is
    above THRESHOLD times the loaded density, both averaged over SMOOTH_DE along x and y."""
    x, y = run.grid(i)[:2]
    n = max(1, round(SMOOTH_DE / (x[1] - x[0])))

    def box(v):  # sum over n x n cells (1D: n); nothing beyond the ends in x, periodic in y
        for axis, mode in ((1, "constant"), (0, "wrap"))[:1 + (len(y) > 1)]:
            pad = [(0, 0), (0, 0)]
            pad[axis] = (n // 2 + 1, (n - 1) // 2)
            v = np.cumsum(np.pad(v, pad, mode=mode), axis=axis)
            v = np.take(v, range(n, v.shape[axis]), axis) - np.take(v, range(v.shape[axis] - n), axis)
        return v

    above = box(run.f(i, "fN_2") / run.n_s0) > THRESHOLD * box(sh.density(x, y))
    return np.where(above.any(axis=1), x[len(x) - 1 - np.argmax(above[:, ::-1], axis=1)], np.nan)


def shocked_plasma(run, sh, i):
    """Snapshot i of a run with tilted sheets, or of its control, for `shock`: the front in
    every row, n_i averaged over y, averages over the plasma between piston and front,
    the number of particles, and the sheets ahead of the front, those loaded at the
    start and those that came in at x_max."""
    x, y = run.grid(i)[:2]
    xp, front, dx = run.piston_x(run.times()[i]), front_rows(run, sh, i), x[1] - x[0]
    n = run.f(i, "fN_2") / run.n_s0
    q = dict(t=run.times()[i] * run.wci, x=x, xp=xp, front=front, n2=n.mean(axis=0),
             number=[int(np.rint(run.f(i, f"fN_{s}") * float(run.a("particles.ppc0"))).sum()) for s in (1, 2)])
    # at least MARGIN_DE from both, or a fifth of the way from one to the other
    margin = min(MARGIN_DE, 0.2 * (np.nanmean(front) - xp)) if np.isfinite(front).any() else np.nan
    m = (x > xp + margin) & (x < front[:, None] - margin)
    if margin > 1.0:
        q["n"], weight = n[m].mean(), n[m].sum()
        q["B"] = np.sqrt(sum(run.f(i, f"fB{c}") ** 2 for c in (1, 2, 3)))[m].mean() / run.bmag
        q["V"] = (n * run.f(i, "fV1_2"))[m].sum() / weight / run.vp
        for s in (1, 2):
            count = np.maximum(run.f(i, f"fN_{s}") * float(run.a("particles.ppc0")), 2.0)  # ions per cell
            P = sum(run.f(i, f"fT{c}{c}_{s}") - run.species[s][1] * run.f(i, f"fN_{s}") * run.f(i, f"fV{c}_{s}") ** 2 for c in (1, 2, 3))
            q[f"T{s}"] = (P * count / (count - 1))[m].sum() / 3 / run.f(i, f"fN_{s}")[m].sum() / run.T0(s)
        cols = (x > xp + margin) & (x < np.nanmin(front) - margin)
        if cols.sum() * dx > 1.0:  # the pair of sheets repeats itself after L_y, its density after L_y / 2
            d = sp.smooth2d(n, max(1, round(2.0 / dx)))[:, cols]
            d = d - d.mean(axis=0)
            q["alike"] = np.mean(d * np.roll(d, len(y) // 2, axis=0)) / np.mean(d ** 2)
    if sh.tilted:
        edge = x[-1] + 0.5 * dx - float(np.ravel(run.a("grid.boundaries.match.ds", 0.0))[-1])
        ahead = (x > np.nanmax(front, initial=xp) + MARGIN_DE) & (x < edge)
        loaded_to = run.x1_0 - float(np.ravel(run.a("grid.boundaries.match.ds", 0.0))[-1])
        q["ahead"] = [(cells.sum(), normal_profiles(run, sh, i, cells)) if cells.sum() * dx > 2 * MARGIN_DE else None
                      for cells in (ahead & (x < loaded_to), ahead & (x > run.x1_0))]
    return q


def region_lines(text):
    """What the reload region at x_max did, from the .info file, one row per shift of the
    window: t, electrons and ions taken out, background and Harris pairs loaded, and the
    time that this run began at (the first row)."""
    return np.array(RELOAD_LINE.findall(text), float).reshape(-1, 6)


def check_number(run, sh, P):
    """Particle number against what was loaded, came in with the window and was left out
    for stopped ions, or was taken out and loaded in the reload region at x_max, by the
    lines in <name>.info. Exact, from the densities."""
    from window_check import LEFT_OUT_LINE

    (x, y), dx = run.grid(0)[:2], (run.x1_0 - run.x0) / int(np.ravel(run.attrs["grid.resolution"])[0])
    per_cell = 0.5 * float(run.a("particles.ppc0"))
    if abs(x[1] - x[0] - dx) > 0.01 * dx:
        return "Particle number: not checked, the field output is downsampled."
    with open(os.path.join(run.outdir, f"{run.a('simulation.name')}.info")) as f:
        text = f.read()
    lines = HARRIS_LINE.findall(text)
    loaded = [int(n) for _, n, kind, _ in lines if kind == "loaded"]
    came = np.array([(float(t), int(n)) for t, n, kind, _ in lines if kind != "loaded"]).reshape(-1, 2)
    left = np.array([m.groups()[:2] for m in LEFT_OUT_LINE.finditer(text)], float).reshape(-1, 2)
    region = region_lines(text)
    start = min([float(since) for *_, since in lines if since] + list(region[:, 5]), default=0.0)  # later than 0 after a restart
    extra = []
    for p in P:
        t = p["t"] / run.wci
        if t > start - 0.01:
            shifted = 0 if len(region) else round((p["x"][0] - run.x0) / dx - 0.5)
            want = round(per_cell * len(y) * (len(x) + shifted))
            pairs = came[came[:, 0] < t + 0.01, 1].sum() - left[left[:, 0] < t + 0.01, 1].sum()
            now = region[region[:, 0] < t + 0.01]
            extra.append([n - want - int(pairs + (now[:, 3:5].sum(axis=1) - now[:, s]).sum()) for s, n in enumerate(p["number"], 1)])
    extra = np.array(extra)
    off = np.abs(extra - extra[0]).max()
    where = f" from t = {start * run.wci:.2f} on, where the lines in the .info file start" if start > 0 else ""
    at_start = f"{loaded[0] if loaded else extra[0, 0]} pairs of the sheets at the start"
    if len(region):
        text = (f" (n0 / 2 per species in the box and {at_start}" * bool(loaded) + " (" * (not loaded) + "; " * bool(loaded) +
                f"at x_max {int(region[:, 1].sum())} electrons and {int(region[:, 2].sum())} ions taken out at the {len(region) - 1} shifts of the "
                f"window, {int(region[:, 3].sum())} background and {int(region[:, 4].sum())} Harris pairs loaded).")
    else:
        text = (f" (n0 / 2 per species in the box and the shifted cells, {at_start}, {int(came[:, 1].sum())} that came in at x_max, "
                f"{int(left[:, 1].sum())} pairs left out for stopped ions).")
    # entity's injector takes the size of a new slab, 3 columns, from its edges in single precision: far along x that
    # leaves out a few pairs (in the reload region they are counted)
    edge = np.float32(run.x1_0 + 3 * dx * np.arange(1, round((P[-1]["x"][0] - P[0]["x"][0]) / (3 * dx)) + 1))
    rounded = per_cell * len(y) * (3 - (edge - (edge - np.float32(3 * dx))).astype(float) / dx).sum()
    if off and not len(region) and 0.5 < off / max(abs(rounded), 1) < 1.5:
        text += (f" About {abs(rounded):.0f} are due to rounding: entity's injector works out how many pairs each of the {len(edge)} "
                 f"new slabs gets ({3 * per_cell * len(y):.0f}) in single precision.")
    # every rank rounds the number of background pairs that it loads
    fewer = loaded[0] - extra[0, 0] if loaded else 0
    return (f"Particle number: off by {off} in {len(extra)} snapshots" + where + text +
            f" All of them, the first one too, hold {abs(fewer)} pairs {'fewer' if fewer > 0 else 'more'}: every rank rounds the "
            "number of background pairs that it loads." * bool(fewer))


def shock_tilted(a, run, sh):
    """`shock` for tilted sheets: the front, the plasma behind it and the sheets ahead of it.
    For a run without sheets the same without the last."""
    P = load(a.outdir, a.bpls, "front")[2]
    runs = [("with the sheets" if sh.tilted else "without sheets", run, P)]
    if a.control:
        crun, csh, C = load(a.control, a.bpls, "front")
        if csh.on:
            sys.exit("shock: --control takes a run without sheets")
        runs.append(("control", crun, C))
    R = []
    for _, r, Q in runs:
        t = np.array([p["t"] for p in Q])
        rows, mean = np.array([p["front"] for p in Q]), np.full(len(Q), np.nan)
        for i, p in enumerate(Q):
            above = np.where(sp.smooth(p["n2"], max(1, round(SMOOTH_DE / (p["x"][1] - p["x"][0])))) > THRESHOLD)[0]
            mean[i] = p["x"][above[-1]] if len(above) else np.nan
        R.append(dict(t=t, xs=np.where(np.isfinite(rows).mean(axis=1) > 0.5, np.nanmean(rows, axis=1), np.nan),
                      avg=mean, rms=np.nanstd(rows, axis=1), xp=np.array([p["xp"] for p in Q])))
    t = R[0]["t"]
    about = (f"Sheets tilted by {sh.tilt:g}°, D = {sh.D:.1f} d_e = {sh.D / sh.L:.1f} L apart, L = {sh.L / run.di:g} d_i, n_cs = {sh.n:g} n0, "
             f"Bg = {run.a('setup.Bg', 0.0):g} B0" if sh.tilted else f"No sheets, θ_Bn = {run.a('setup.Btheta', 0.0):g}°")
    lines = [f"# Shock {'and tilted' if sh.tilted else 'without'} current sheets: {os.path.basename(run.outdir)}", "",
             f"{about}, ppc0 = {run.a('particles.ppc0'):g}, runtime {t[-1]:.1f}/Ω_ci.", "", *sh.turned(),
             f"Front: in every row of cells along x the last point where n_i (mean over {SMOOTH_DE:g} d_e) is {THRESHOLD:g} times the "
             f"density loaded there. Speed: line fit from t = {a.tform:g}/Ω_ci on, with the error from the scatter about it.", ""]
    rows = []
    for name, key in (("front, mean over the rows", "xs"), ("front of n_i averaged over y (above 2 n0)", "avg")):
        row = [name]
        for (_, r, _), q in zip(runs, R):
            v, err, sd = (u * f for u, f in zip(speed(dict(t=q["t"], xs=q[key]), a.tform, q["t"][-1]), (run.wci, run.wci, 1.0)))
            row += [f"{v:.4f} ± {err:.4f} c = {v / run.vp:.3f} v_p (M_A = {v / run.vA:.1f})", f"{sd:.2f}"]
        rows.append(row)
    lines += table(["speed"] + [h for name, *_ in runs for h in (name, "rms [d_e]")], rows)
    late = [q["t"] >= a.tform for q in R]
    lines += ["", "The front is uneven along y by " + " / ".join(f"{np.nanmean(q['rms'][m]):.2f}" for q, m in zip(R, late)) +
              " d_e rms" + " (control)" * bool(a.control) + ".", ""]

    def behind(Q, m, key):
        v = [p[key] for p, use in zip(Q, m) if use and key in p]
        return f"{np.mean(v):.3f}" if v else "nan"

    lines += table(["between piston and front"] + [name for name, *_ in runs],
                   [[lab] + [behind(Q, m, key) for (*_, Q), m in zip(runs, late)] for key, lab in
                    (("n", "n_i / n0"), ("B", "B / B0 (magnitude)"), ("T2", "T_i / T0"), ("T1", "T_e / T0"), ("V", "V_x,i / v_p"),
                     ("alike", "correlation of n_i (mean over 2 x 2 d_e) with itself L_y / 2 further on"))])
    lines += ["", f"(Averages over t ≥ {a.tform:g}/Ω_ci, {MARGIN_DE:g} d_e from the piston and the front, or a fifth of their distance if that is less.)", ""]

    if not sh.tilted:
        write(a.out, "shock", lines + [check_number(run, sh, P)])
        return plot_shock_tilted(a, run, sh, runs, R, None)

    # the sheets ahead of the front, averaged over the snapshots: both together, or on their own if they differ
    groups, core = [("derived", None)], sh.n * sh.L * math.tanh(1.0 / sh.L)
    rows = [("derived", f"{sh.L:.3f}", f"{1 + core:.3f}", f"{1e3 * sh.jfac * sh.B / sh.L * core / sh.n:.2f}", "–")]
    for k, name in enumerate(("loaded at the start", "came in at x_max")):
        found = [p["ahead"][k] for p in P if p["ahead"][k]]
        if not found:
            continue
        x, w = found[0][1]["x"], [c for c, _ in found]
        times = [p["t"] for p in P if p["ahead"][k]]
        each = [{key: np.average([q["each"][j][key] for _, q in found], axis=0, weights=w) for key in ("By", "n2", "Jz")} for j in (0, 1)]
        width = [fit_sheet(dict(q, x=x), sh, sh.B)["w"] for q in each]
        mean = {key: np.average([q[key] for _, q in found], axis=0, weights=w) for key in ("By", "n2", "Jz")}
        for label, q, wide in ([("", mean, np.mean(width))] if sh.mirrored else zip((", p = +1", ", p = −1"), each, width)):
            near = np.abs(x) < 1.0
            rows.append((name + label, f"{wide:.3f}", f"{q['n2'][near].mean():.3f}", f"{1e3 * q['Jz'][near].mean():.2f}", f"{times[0]:.1f}-{times[-1]:.1f}"))
        groups.append((name, dict(mean, x=x)))
    lines += table([f"sheets more than {MARGIN_DE:g} d_e ahead of the front", "half-width of B (tanh fit) [d_e]",
                    "n_i within 1 d_e of the centre [n0]", ("J_z" if sh.mirrored else "J along their current") + " there [1e-3 q0 n0 c]", "t [1/Ω_ci]"], rows)
    lines += ["", check_number(run, sh, P)]
    write(a.out, "shock", lines)
    plot_shock_tilted(a, run, sh, runs, R, groups)


def plot_shock_tilted(a, run, sh, runs, R, groups):
    plt = style()
    di, P, r = run.di, runs[0][2], R[0]
    t, dx = r["t"], P[0]["x"][1] - P[0]["x"][0]
    fig, ax = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    X = np.arange(P[0]["x"][0], P[-1]["x"][-1] + dx / 2, dx)
    S = np.array([np.interp(X, p["x"], sp.smooth(p["n2"], 5), left=np.nan, right=np.nan) for p in P])
    im = ax[0, 0].imshow(S, origin="lower", aspect="auto", interpolation="nearest", cmap=cmap("blue"), vmin=0, vmax=5,
                         extent=[X[0] / di, X[-1] / di, t[0], t[-1]])
    fig.colorbar(im, ax=ax[0, 0]).outline.set_visible(False)
    ax[0, 0].plot(r["xs"] / di, t, color=INK, lw=0.9, label="front, mean over the rows")
    ax[0, 0].plot(r["xp"] / di, t, color=INK, lw=0.9, ls=(0, (4, 3)), label="piston")
    ax[0, 0].set(xlabel=r"$x\ [d_i]$ (upstream at rest)", ylabel=r"$t\ [\Omega_{ci}^{-1}]$", title=r"Ion density $n_i/n_0$, mean over $y$")
    ax[0, 0].grid(False)
    ax[0, 0].legend(loc="lower right")
    v = speed(r, a.tform, t[-1])[0]
    v = v if np.isfinite(v) else run.vp * 1.4 / run.wci
    for (name, *_), q, colour in zip(runs, R, (BLUE, ORANGE)):
        y = (q["xs"] - v * q["t"]) / di
        ax[0, 1].plot(q["t"], y, color=colour, label=name)
        ax[0, 1].fill_between(q["t"], y - q["rms"] / di, y + q["rms"] / di, color=colour, alpha=0.2, lw=0)
    ax[0, 1].set(xlabel=r"$t\ [\Omega_{ci}^{-1}]$", title=rf"Front $x_s - vt$ $[d_i]$, $v$ = {v * run.wci:.4f} c (band: rms along $y$)")
    ax[0, 1].legend()
    i = len(P) - 1
    (x, y), n = run.grid(i)[:2], sp.smooth2d(run.f(i, "fN_2") / run.n_s0, 3)
    near = x < np.nanmax(P[i]["front"], initial=x[0]) + 8 * di
    im = ax[1, 0].imshow(n[:, near], origin="lower", aspect="equal", interpolation="bilinear", cmap=cmap("blue"), vmin=0, vmax=6,
                         extent=[x[0] / di, x[near][-1] / di, y[0] / di, y[-1] / di])
    fig.colorbar(im, ax=ax[1, 0]).outline.set_visible(False)
    ax[1, 0].plot(P[i]["front"] / di, y / di, ".", color=INK, ms=1.5)
    ax[1, 0].set(xlabel=r"$x\ [d_i]$", ylabel=r"$y\ [d_i]$", title=rf"$n_i/n_0$ and the front, $t\,\Omega_{{ci}}$ = {t[-1]:.1f}")
    ax[1, 0].grid(False)
    if sh.tilted:
        u = np.linspace(-sh.D / 2, sh.D / 2, 400)
        ax[1, 1].plot(u / di, np.tanh(u / sh.L), zorder=3, label="derived", **REF)
        ax[1, 1].plot(u / di, sh.n_up(u), zorder=3, **REF)
        for (name, q), colour in zip(groups[1:], (TIMES[1], TIMES[3])):
            ax[1, 1].plot(q["x"] / di, q["By"] / sh.B, color=colour, label=f"{name}: $B$ and $n_i$")
            ax[1, 1].plot(q["x"] / di, q["n2"], color=colour)
        ax[1, 1].set(xlabel=r"distance from the sheet along its normal $[d_i]$", title=r"The sheets ahead of the front: $B/B_0$ along the sheet and $n_i/n_0$")
        ax[1, 1].legend(loc="lower right")
    else:
        ax[1, 1].set_axis_off()
    path = os.path.join(a.out, "shock.png")
    fig.savefig(path, dpi=120)
    print(f"wrote {path}")


def cmd_shock(a):
    run = Run(a.outdir, bpls=a.bpls, units="ion")
    if Sheet(run).tilted or not Sheet(run).on:
        return shock_tilted(a, run, Sheet(run))
    run, sh, P = load(a.outdir, a.bpls)
    r = track(run, sh, P)
    ctl = None
    if a.control:
        crun, csh, C = load(a.control, a.bpls)
        ctl = (crun, C, track(crun, csh, C))
    t = r["t"]
    hit, out = crossing(r, sh)
    if ctl and ctl[2]["t"][-1] < t[-1] - 1.5 * (t[1] - t[0]):
        sys.exit(f"shock: the control ends at t = {ctl[2]['t'][-1]:.1f}/Omega_ci, before the run ({t[-1]:.1f})")
    lines = [f"# Shock and current sheet: {os.path.basename(run.outdir)}", "",
             f"{run.dim}D, sheet at x_cs = {sh.x / run.di:g} d_i, L = {sh.L / run.di:g} d_i, "
             f"n_cs = {sh.n:g} n0, ppc0 = {run.a('particles.ppc0'):g}, "
             f"runtime {t[-1]:.1f}/Ω_ci.", "",
             f"The shock front enters the sheet (x_cs − 2 L) at t = {hit:.2f} and leaves it "
             f"(x_cs + 2 L) at t = {out:.2f}/Ω_ci.", ""]

    # --- shock speed --------------------------------------------------------
    c_unit = run.wci  # d_e per 1/Omega_ci -> c
    head = ["shock speed", "with the sheet", "rms [d_e]"] + (["control", "rms [d_e]", "deviation"] if ctl else [])
    rows = []
    for lab, t0, t1 in (("before the sheet", a.tform, hit - 0.2), ("after the sheet", out + a.tsettle, t[-1])):
        lab += f" (t = {t0:.1f}-{t1:.1f}/Ω_ci)" if t1 > t0 else ""
        if t1 - t0 < 3.0:  # the front advances in cycles of about 5/Omega_ci
            rows.append([lab, "not measured (less than 3/Ω_ci)"] + ["–"] * (len(head) - 2))
            continue
        v, err, sd = speed(r, t0, t1)
        row = [lab, f"{v * c_unit:.4f} ± {err * c_unit:.4f} c = {v * c_unit / run.vp:.2f} v_p "
               f"(M_A = {v * c_unit / run.vA:.1f})", f"{sd:.2f}"]
        if ctl:
            vc, errc, sdc = speed(ctl[2], t0, t1)
            row += [f"{vc * c_unit:.4f} ± {errc * c_unit:.4f} c = {vc * c_unit / run.vp:.2f} v_p", f"{sdc:.2f}",
                    f"{100 * (v / vc - 1):+.1f} ± {100 * math.hypot(err / v, errc / vc):.1f}%"]
        rows.append(row)
    lines += table(head, rows)
    lines += ["", "(Errors: scatter of the front about the line. The front advances in cycles, so the speed over a few "
              "1/Ω_ci depends on their phase.)"]
    if ctl:
        dxs = r["xs"] - np.interp(t, ctl[2]["t"], ctl[2]["xs"])
        m1, m2 = (t >= 0.5 * hit) & (t <= hit - 0.2), t >= out
        lines += ["", f"Shock position against the control: {np.nanmean(dxs[m1]):+.2f} ± "
                  f"{np.nanstd(dxs[m1]):.2f} d_e before the sheet; after it between {np.nanmin(dxs[m2]):+.1f} and "
                  f"{np.nanmax(dxs[m2]):+.1f}, over the last 1/Ω_ci {np.nanmean(dxs[t > t[-1] - 1]):+.1f} d_e "
                  f"({r['xs'][-1] - sh.x:.0f} d_e beyond x_cs)."]

    # --- downstream on each side of the null --------------------------------
    keys = [("n2", "n_i / n0"), ("Bt", "B / B0 (magnitude)"), ("T2", "T_i / T0"), ("T1", "T_e / T0"), ("Vx2", "V_x,i / v_p")]
    late = np.where(t >= min(out + a.tlate, 0.5 * (out + t[-1])))[0]

    def side(Q, idx, lo, hi):
        """Mean over snapshots idx of the averages between lo(i) and hi(i)."""
        o = {}
        for k, _ in keys:
            o[k] = np.nanmean([region(Q[i], lo(i), hi(i), k) for i in idx])
        o["T1"] /= run.T0(1)
        o["T2"] /= run.T0(2)
        o["Vx2"] /= run.vp
        return o

    d0 = r["x0"] - r["xp"]  # distance of the null from the piston
    A = side(P, late, lambda i: r["xp"][i] + MARGIN_DE,
             lambda i: min(r["x0"][i] - MARGIN_DE / 2, r["xs"][i] - MARGIN_DE))
    B = side(P, late, lambda i: r["x0"][i] + MARGIN_DE / 2, lambda i: r["xs"][i] - MARGIN_DE)
    cols = [A, B]
    head = ["downstream", "piston side of the null", "shock side of the null"]
    if ctl:
        cr, C = ctl[2], ctl[1]
        ci = [int(np.argmin(np.abs(cr["t"] - t[i]))) for i in late]
        back = dict(zip(ci, late))
        cols.append(side(C, ci, lambda j: cr["xp"][j] + MARGIN_DE,
                         lambda j: min(cr["xp"][j] + d0[back[j]] - MARGIN_DE / 2, cr["xs"][j] - MARGIN_DE)))
        cols.append(side(C, ci, lambda j: cr["xp"][j] + d0[back[j]] + MARGIN_DE / 2, lambda j: cr["xs"][j] - MARGIN_DE))
        head += ["control, same distance from the piston", "control, rest"]
    lines += ["", f"Downstream averages over t = {t[late[0]]:.1f}-{t[-1]:.1f}/Ω_ci, "
              f"{MARGIN_DE:g} d_e from the piston and the shock and {MARGIN_DE / 2:g} d_e from the null:", ""]
    lines += table(head, [[lab] + [f"{c[k]:.3f}" for c in cols] for k, lab in keys])

    # --- the null -----------------------------------------------------------
    N = {k: np.full(len(P), np.nan) for k in ("n", "Ti", "Te", "Vx", "Jz", "flux", "mass", "A")}
    # upstream plasma that is in the box from the start and that no edge disturbs, until the shock arrives
    x_end = P[0]["x"][-1] - float(np.ravel(run.a("grid.boundaries.match.ds", 0.0))[-1])
    rest = (max(sh.x + 5 * sh.L, x_end - 8 * run.di), x_end)
    for i, p in enumerate(P):
        x0 = r["x0"][i]
        if not np.isfinite(x0):
            continue
        near = np.abs(p["x"] - x0) < 1.0
        N["n"][i] = p["n2"][near].mean()
        N["Ti"][i], N["Te"][i] = p["T2"][near].mean() / run.T0(2), p["T1"][near].mean() / run.T0(1)
        N["Vx"][i], N["Jz"][i] = p["Vx2"][near].mean() / run.vp, p["Jz"][near].mean()
        m = (p["x"] > r["xp"][i]) & (p["x"] < x0)
        dx = p["x"][1] - p["x"][0]
        N["flux"][i], N["mass"][i] = np.sum(p["By"][m]) * dx * -sh.sign, np.sum(p["n2"][m]) * dx
        if not r["xs"][i] > rest[0] - 10.0:
            m = (p["x"] > rest[0]) & (p["x"] < rest[1])
            beyond = np.cumsum(p["By"] * (p["x"] >= x0)) * dx * sh.sign
            # against the flux up to where the same plasma was loaded, which its ion column gives
            x_load = run.x0 + np.cumsum(p["n2"]) * dx - 2 * sh.n * sh.L
            N["A"][i] = np.mean(beyond[m] - loaded_flux(run, sh, x_load[m]))
    pre, post = np.where((t > 0) & (t < hit - 0.5))[0], late
    mean = {}  # mean J_z in the frame of the null and half-width of the mean B_y
    for lab, idx in ((f"before (t < {hit - 0.5:.1f})", pre), (f"t = {out:.1f}-{t[post[0]]:.1f}",
                     np.where((t >= out) & (t < t[post[0]]))[0]),
                     (f"t = {t[post[0]]:.1f}-{t[-1]:.1f}", post)):
        if len(idx):
            (xi, by), (_, jz) = (around_null(P, r, idx, k, 3 * sh.L) for k in ("By", "Jz"))
            mean[lab] = (xi, sp.smooth(jz, 5) * sh.sign, half_width(xi, by * sh.sign, 0.0, 3 * sh.L))
    rows = []
    for lab, v, unit, fmt in (("density", N["n"], "n0", ".2f"), ("T_i", N["Ti"], "T0", ".2f"),
                              ("T_e", N["Te"], "T0", ".2f"), ("V_x,i", N["Vx"], "v_p", ".3f"),
                              ("J_z", 1e3 * N["Jz"], "1e-3 q0 n0 c", ".2f")):
        rows.append((f"{lab} [{unit}]", f"{np.nanmean(v[pre]):{fmt}}",
                     f"{np.nanmean(v[post]):{fmt}} ± {np.nanstd(v[post]):{fmt}}"))
    lines += ["", "At the field null (within 1 d_e), before the shock arrives (t < "
              f"{hit - 0.5:.1f}/Ω_ci) and at the end (t > {t[post[0]]:.1f}/Ω_ci):", ""]
    lines += table(("quantity", "before", "end"), rows)
    lines += ["", "Mean profiles in the frame of the null:", ""]
    rows = []
    for lab, (xi, jz, w) in mean.items():
        k = [np.argmax(np.where(side * xi >= 0, jz, -np.inf)) for side in (-1, 1)]
        rows.append((lab, f"{w:.2f}", f"{1e3 * jz[len(xi) // 2]:.1f}",
                     " and ".join(f"{1e3 * jz[j]:.1f} at {xi[j]:+.1f} d_e" for j in k)))
    lines += table(("averaged over", "half-width of B_y [d_e]", "J_z at the null [1e-3 q0 n0 c]",
                    "largest J_z on the piston's and the shock's side"), rows)
    f0 = run.bmag * (sh.x - run.x0 - sh.L * math.log(2.0))
    m0 = sh.x - run.x0 + sh.n * sh.L
    lines += ["", f"Magnetic flux between the piston and the null: {np.nanmean(N['flux'][post]):.1f} B0 d_e at the end, "
              f"{np.nanmean(N['flux'][pre]):.1f} before the shock, {f0:.1f} loaded; ions {np.nanmean(N['mass'][post]):.1f} "
              f"n0 d_e, {m0:.1f} loaded."]
    after = (t >= out + a.tsettle) & np.isfinite(N["A"])
    if after.any():
        lost = np.nanmean(N["A"][pre]) - N["A"]
        lines[-1] += (f" Annihilated at the null, measured from the upstream plasma at x = {rest[0]:.0f}-{rest[1]:.0f} d_e: "
                      f"{np.nanmean(lost[(t >= out) & (t < out + 0.2)]):.2f} B0 d_e when the front leaves the sheet, "
                      f"{lost[after].mean():.2f} ± {lost[after].std():.2f} from t = {out + a.tsettle:.1f} "
                      f"to {t[after][-1]:.1f}.")

    if run.files["particles"]:
        pctl = ctl if ctl and ctl[0].files["particles"] else None
        F = ions_ahead(run, r)
        lines += ["", "Reflected ions ahead of the front (u_x > 0.8 v_p, more than 2 d_e ahead):", ""]
        head, cols = ["t [1/Ω_ci]", "column density [n0 d_e]", "99% within [d_e]"], [F[:, 0], F[:, 1], F[:, 2]]
        if pctl:
            G = ions_ahead(pctl[0], pctl[2])
            head += ["control: column density", "99% within"]
            cols += [np.interp(F[:, 0], G[:, 0], G[:, k]) for k in (1, 2)]
        lines += table(head, [(f"{c[0]:.1f}", *(f"{v:.1f}" for v in c[1:])) for c in zip(*cols) if c[0] > 1])
        plot_phase(a, run, r, pctl, hit, out)

    lines += checks(run, sh, P, r)
    write(a.out, "shock", lines)
    plot_shock(a, run, P, r, N, mean, ctl, hit, out)


def ions(run, i):
    """x [d_e] and u_x / v_p of the ions in particle output i."""
    x, u = (np.ravel(v) for v in run.raw("particles", i, ["pX1_2", "pU1_2"]))
    return x, u / run.vp


def ions_ahead(run, r):
    """For every particle output: t, column density [n0 d_e] of the ions more than
    2 d_e ahead of the front with u_x > 0.8 v_p (5 thermal speeds here, so none of
    the upstream's own), and the distance from the front that holds 99% of them."""
    x, y = run.grid(0)[:2] if run.dim >= 2 else (run.grid(0)[0], [0.0])
    per_de = 0.5 * float(run.a("particles.ppc0")) * len(y) / (x[1] - x[0]) / float(run.a("output.particles.stride", 1))
    rows = []
    for i, t in enumerate(run.times("particles") * run.wci):
        x, u = ions(run, i)
        d = x - np.interp(t, r["t"], r["xs"])
        d = d[(d > 2.0) & (u > 0.8)]
        rows.append((t, len(d) / per_de, np.percentile(d, 99) if len(d) else np.nan))
    return np.array(rows)


def checks(run, sh, P, r):
    """Particle number, Gauss's law and the x_max edge (window_check.py)."""
    import window_check as wc

    lines = ["", "## Checks", ""]
    ppc0, ds = float(run.a("particles.ppc0")), float(np.ravel(run.a("grid.boundaries.match.ds", 0.0))[-1])
    ny = len(run.grid(0)[1]) if run.dim >= 2 else 1
    meta = dict(ppc=ppc0, ds=ds, wci=run.wci, ny=ny)
    order = int(run.a("algorithms.deposit.order", 3))
    if not run.files["particles"]:
        g, why = None, "no particle output"
    elif order > 3:
        g, why = None, f"window_check.py knows shapes up to S3, not S{order}"
    else:
        g, why = wc.gauss(run, meta, order, r)
    if g is None:
        lines += [f"Particle number and Gauss's law: not checked ({why})."]
    else:
        # window_check expects the uniform background only: the rest is the sheet's
        extra = [tuple(n - s["expect"] for n in s["npart"]) for s in g["snaps"]]
        want = 0.5 * ppc0 * ny * 2 * sh.n * sh.L / g["snaps"][0]["dx"]
        with open(os.path.join(run.outdir, f"{run.a('simulation.name')}.info")) as f:
            region = region_lines(f.read())
        new = "and the shifted cells"
        if len(region):  # what it has gained at x_max, in place of the background of the shifted cells
            box = round(0.5 * ppc0 * ny * int(np.ravel(run.attrs["grid.resolution"])[0]))
            new = f"at the start, what the reload region has gained at {len(region) - 1} shifts of the window"
            for k, s in enumerate(g["snaps"]):
                now = region[region[:, 0] < s["t"] + 0.01]
                extra[k] = tuple(n - box - int((now[:, 3:5].sum(axis=1) - now[:, e]).sum()) for e, n in enumerate(s["npart"], 1))
        ok = all(e == extra[0] for e in extra) and extra[0][0] == extra[0][1]
        lines += [f"Particle number: n0 / 2 per species in the box {new}, plus the sheet's "
                  f"{extra[0][0]} per species (derived: {want:.0f}): "
                  + ("the same in all" if ok else "NOT constant over the") + f" {len(extra)} snapshots."]
        if not ok:
            lines += [f"  t = {s['t'] * run.wci:.2f}: e-/i+ beyond the background = {e}" for s, e in zip(g["snaps"], extra)]
        lines += ["", f"Gauss's law, R = (div E − k F^N ρ) / (k n_e0) per node (k = {g['k']:.4g}, thermal "
                  f"fluctuation of F^N ρ ~{np.nanmean([s['fluct'] for s in g['snaps']]):.2g} n_e0). Near: up to 5 d_e "
                  "from the piston. From x_max: plasma that came in through x_max.", ""]
        up = np.nanmean([s["up_fluct"] for s in g["snaps"]])
        rows = [(f"{s['t'] * run.wci:.2f}", f"{s['bulk_rel']:.1e}", f"{s['near_max']:.1e}" +
                 ("" if s["clean"] else " (*)"), f"{s['near_sum']:+.1e}",
                 f"{s['thru_abs'] / up:.2f}" if np.isfinite(s["thru_abs"]) else "–") for s in g["snaps"]]
        lines += table(("t [1/Ω_ci]", "bulk rms R / rms ρ", "max abs R near the piston", "net R near the piston [n_e0 d_e]",
                        "from x_max: rms R / upstream ρ"), rows)
        if not all(s["clean"] for s in g["snaps"]):
            lines += ["", "(*) nodes that were in the MATCH layer earlier"]
    if run.window and ds > 0:
        lines += ["", "Edge at x_max (time averages, t ≥ 1/Ω_ci, more than 60 d_e ahead of the shock); "
                  "∥ and ⊥ to B = B_y:", ""]
        acc = {}
        for p, xs in zip(P, r["xs"]):
            x, xm = p["x"], p["x"][-1] + 0.5 * (p["x"][1] - p["x"][0])
            if p["t"] < 1.0 or (np.isfinite(xs) and xs > xm - ds - 40.0 - 60.0):
                continue
            for lab, m in (("ds to ds + 40 d_e below x_max", (x > xm - ds - 40) & (x < xm - ds)),
                           ("MATCH layer", x >= xm - ds)):
                far = sh.sign * run.bmag if sh.on else 1.0
                acc.setdefault(lab, []).append((
                    p["n2"][m].mean(), np.nanmean(p["T1"][m]) / run.T0(1), np.nanmean(p["Ty1"][m]) / run.T0(1),
                    np.nanmean(p["Tx1"][m] + p["Tz1"][m]) / 2 / run.T0(1), np.nanmean(p["T2"][m]) / run.T0(2),
                    p["By"][m].mean() / far))
        rows = [[f"{lab} ({len(v)} snapshots)"] + [f"{x:.4f}" for x in np.mean(v, axis=0)] for lab, v in acc.items()]
        lines += table(("region", "n_i / n0", "T_e / T0", "T_e∥", "T_e⊥", "T_i / T0", "B_y / upstream"), rows) \
            if rows else ["no such snapshot: the shock is always closer"]
    return lines


def plot_phase(a, run, r, ctl, hit, out):
    """Ion phase space x - u_x around the front before, during and after the crossing."""
    from matplotlib.colors import LogNorm

    plt = style()
    runs = [(run, r, "with the sheet")] + ([(ctl[0], ctl[2], "control, no sheet")] if ctl else [])
    tp = run.times("particles") * run.wci
    idx = sorted({int(np.argmin(np.abs(tp - v))) for v in (hit - 0.2, out, out + 0.9, out + 2.7)})
    fig, ax = plt.subplots(len(idx), len(runs), figsize=(6.4 * len(runs) + 0.8, 1.9 * len(idx) + 0.5),
                           sharex=True, sharey=True, squeeze=False, constrained_layout=True)
    for row, i in zip(ax, idx):
        for axis, (q, rq, lab) in zip(row, runs):
            j = int(np.argmin(np.abs(q.times("particles") * q.wci - tp[i])))
            t = q.times("particles")[j] * q.wci
            x, u = ions(q, j)
            H, xe, ue = np.histogram2d((x - np.interp(t, rq["t"], rq["xs"])) / q.di, u, (300, 150), ((-10, 9), (-1.7, 4)))
            im = axis.pcolormesh(xe, ue, np.where(H > 0, H, np.nan).T, cmap=cmap("blue"), norm=LogNorm(0.7, 100),
                                 rasterized=True)
            if np.isfinite(rq["x0"]).any():
                axis.axvline((np.interp(t, rq["t"], rq["x0"]) - np.interp(t, rq["t"], rq["xs"])) / q.di, **REF)
            axis.set_title(rf"{lab}, $t\,\Omega_{{ci}}$ = {t:.1f}")
        row[0].set_ylabel(r"$u_{x,i}/v_p$")
    for axis in ax[-1]:
        axis.set_xlabel(r"$(x - x_s)/d_i$ (from the front; dashed: field null)")
    fig.colorbar(im, ax=ax, pad=0.015, aspect=50, label="ions per bin").outline.set_visible(False)
    path = os.path.join(a.out, "phase.png")
    fig.savefig(path, dpi=130)
    print(f"wrote {path}")


def plot_shock(a, run, P, r, N, mean, ctl, hit, out):
    plt = style()
    di, t = run.di, r["t"]
    fig, ax = plt.subplots(3, 3, figsize=(14.5, 12.5))
    # space-time diagrams in the lab frame
    dx = P[0]["x"][1] - P[0]["x"][0]
    X = np.arange(P[0]["x"][0], P[-1]["x"][-1] + dx / 2, dx)
    for axis, title, cm, lim, f in (
            (ax[0, 0], r"Ion density $n_i/n_0$", "blue", (0, 6), lambda p: p["n2"]),
            (ax[0, 1], r"$B_y/B_0$", "diverging", (-5, 5), lambda p: p["By"] / run.bmag),
            (ax[0, 2], r"Ion temperature $T_i/T_0$", "orange", None, lambda p: p["T2"] / run.T0(2))):
        S = np.array([np.interp(X, p["x"], sp.smooth(f(p), 5), left=np.nan, right=np.nan) for p in P])
        lim = lim or (0, np.nanpercentile(S, 99.5))
        im = axis.imshow(S, origin="lower", aspect="auto", interpolation="nearest", cmap=cmap(cm), vmin=lim[0],
                         vmax=lim[1], extent=[X[0] / di, X[-1] / di, t[0], t[-1]])
        fig.colorbar(im, ax=axis, pad=0.02).outline.set_visible(False)
        axis.plot(r["xs"] / di, t, color=INK, lw=0.8)
        axis.plot(r["x0"] / di, t, color=INK, lw=1.2, ls=(0, (4, 3)))
        axis.set(xlabel=r"$x\ [d_i]$ (upstream at rest)", ylabel=r"$t\ [\Omega_{ci}^{-1}]$", title=title,
                 xlim=(X[0] / di, (np.nanmax(r["xs"]) + 80) / di))
        axis.grid(False)
    ax[0, 0].plot([], [], color=INK, lw=0.8, label="shock front")
    ax[0, 0].plot([], [], color=INK, lw=1.2, ls=(0, (4, 3)), label="field null")
    ax[0, 0].legend(loc="lower right")
    # shock position
    axis = ax[1, 0]
    v = next(v for v in (speed(r, *w)[0] for w in ((min(a.tform, hit / 2), hit - 0.2), (0, t[-1]))) if np.isfinite(v))
    curves = ([(ctl[2], ORANGE, "control, no sheet")] if ctl else []) + [(r, BLUE, "with the sheet")]
    for q, c, lab in curves:
        axis.plot(q["t"], (q["xs"] - v * q["t"]) / di, color=c, label=lab)
    y = np.concatenate([((q["xs"] - v * q["t"]) / di)[q["t"] > 1.5] for q, _, _ in curves])
    axis.set(xlabel=r"$t\ [\Omega_{ci}^{-1}]$", xlim=(1, t[-1]), ylim=(np.nanmin(y) - 0.3, np.nanmax(y) + 0.8),
             title=rf"Shock position $x_s - vt$ $[d_i]$, $v$ = {v * run.wci:.4f} c")
    # profiles around the crossing, measured from the piston
    times = (hit - 0.5, 0.5 * (hit + out), out + 1.0, t[-1])
    for axis, key, title in ((ax[1, 1], "n2", r"Ion density $n_i/n_0$"), (ax[1, 2], "By", r"$B_y/B_0$")):
        for tt, c in zip(times, TIMES):
            i = int(np.argmin(np.abs(t - tt)))
            axis.plot((P[i]["x"] - r["xp"][i]) / di, sp.smooth(P[i][key], 3), lw=1.0, color=c,
                      label=rf"$t\,\Omega_{{ci}}$ = {t[i]:.1f}")
        lo, hi = axis.get_ylim()
        axis.set(xlabel=r"$(x - x_p)/d_i$ (from the piston)", title=title,
                 xlim=(0, (np.nanmax(r["xs"] - r["xp"]) + 30) / di), ylim=(lo, hi + 0.2 * (hi - lo)))
    # the null
    axis = ax[2, 0]
    for y, c, lab in ((N["n"], BLUE, "density"), (N["Ti"], ORANGE, r"$T_i$"), (N["Te"], AQUA, r"$T_e$")):
        axis.semilogy(t, y / np.nanmean(y[(t > 0) & (t < hit - 0.5)]), color=c, label=lab)
    axis.set(title="At the field null, relative to before the shock")
    axis = ax[2, 1]
    for (lab, (xi, jz, _)), c in zip(mean.items(), (TIMES[0], TIMES[2], TIMES[3])):
        axis.plot(xi / di, 1e3 * jz, color=c, label=re.sub(r"\bt (?=[=<])", r"$t\\,\\Omega_{ci}$ ", lab))
    axis.set(xlabel=r"$(x - x_{null})/d_i$", title=r"Mean current around the null, $J_z$ $[10^{-3}\,q_0 n_0 c]$")
    # compression on both sides
    axis = ax[2, 2]
    for key, c, lab in (("n2", BLUE, r"$n_i/n_0$"), ("Bt", ORANGE, r"$|B|/B_0$")):
        for ls, side, lo, hi in (("-", "piston side", r["xp"] + MARGIN_DE,
                                  np.fmin(r["x0"] - MARGIN_DE / 2, r["xs"] - MARGIN_DE)),
                                 ((0, (4, 2)), "shock side", r["x0"] + MARGIN_DE / 2, r["xs"] - MARGIN_DE)):
            axis.plot(t, [region(p, lo[i], hi[i], key) for i, p in enumerate(P)], color=c, ls=ls, lw=1.2,
                      label=f"{lab}, {side}")
    axis.set(title="Downstream averages on each side of the null", ylim=(2, 5))
    for axis in (ax[2, 0], ax[2, 2]):
        axis.set_xlabel(r"$t\ [\Omega_{ci}^{-1}]$")
    for axis in (ax[1, 0], ax[2, 0], ax[2, 2]):
        axis.axvspan(hit, out, color=GRID, alpha=0.7, lw=0, label="front crosses the sheet")
    for axis in ax[1:].flat:
        axis.legend(**(dict(loc="upper left", ncols=2) if axis in (ax[1, 1], ax[1, 2]) else {}))
    fig.tight_layout()
    path = os.path.join(a.out, "shock.png")
    fig.savefig(path, dpi=120)
    print(f"wrote {path}")


# --------------------------------------------------------------------------- #
#  Test 3: tearing of the sheet in 2D                                          #
# --------------------------------------------------------------------------- #


def loaded_flux(run, sh, x):
    """Flux of the loaded field between the null and x [B0 d_e]: B L ln cosh((x - x_cs) / L)."""
    u = (x - sh.x) / sh.L
    return run.bmag * sh.L * (u + np.log1p(np.exp(-2 * u)) - math.log(2.0))


def flux_function(run, sh, i):
    """x, y and A_z(y, x) [B0 d_e] of snapshot i: B_x = dA/dy, B_y = -dA/dx (times the sign
    of a facing sheet). It solves laplacian(A) = dB_x/dy - dB_y/dx, with dA/dx = -B_y at both
    ends in x and y periodic: the A that fits B_x and B_y best. Integrating them would be
    wrong: the MATCH layer of a moving window damps B_x and B_y separately, which leaves
    div B != 0 in the plasma it has passed. A is 0 at the null of the loaded sheet (tilted:
    of those with p = +1), as the upstream edge tells (without a piston: the whole box).
    Tilted sheets with setup.clock and a guide field: without the part lean S, which is not
    periodic (Sheet.flux)."""
    x, y = run.grid(i)[:2]
    dx, dy, ny = x[1] - x[0], y[1] - y[0], len(y)
    bx, by = (sh.sign * run.f(i, v) for v in ("fB1", "fB2"))
    # what B asks for as the difference of A between a cell and the next one along x and y
    gx, gy = -0.5 * dx * (by + np.roll(by, -1, axis=1)), 0.5 * dy * (bx + np.roll(bx, -1, axis=0))
    if not run.periodic_x:
        gx[:, -1] = 0.0
    w = (dx / dy) ** 2
    F = np.fft.rfft(np.roll(gx, 1, axis=1) - gx + w * (np.roll(gy, 1, axis=0) - gy), axis=0)
    lam = w * (2.0 - 2.0 * np.cos(2.0 * np.pi * np.arange(len(F)) / ny))  # of the second difference along y
    if run.periodic_x:
        both = lam[:, None] + 2.0 - 2.0 * np.cos(2.0 * np.pi * np.arange(len(x)) / len(x))
        both[0, 0] = np.inf  # the mean of A is free
        F = np.fft.ifft(np.fft.fft(F, axis=1) / both, axis=1)
    else:  # a tridiagonal system along x for every mode along y but the mean
        up = np.zeros_like(F)
        for j in range(len(x)):
            d = lam[1:] + (1.0 if j in (0, len(x) - 1) else 2.0) - (up[1:, j - 1] if j else 0.0)
            up[1:, j] = 1.0 / d
            F[1:, j] = (F[1:, j] + (F[1:, j - 1] if j else 0.0)) / d
        for j in range(len(x) - 2, -1, -1):
            F[1:, j] += up[1:, j] * F[1:, j + 1]
        F[0] = np.append(0.0, np.cumsum(gx.sum(axis=0)[:-1]))
    A = np.fft.irfft(F, ny, axis=0)
    if sh.tilted:
        m = x > x[-1] - 20.0 if run.piston else slice(None)
        if not run.periodic_x:
            A = A - sh.lean * sh.c * (x - sh.shift)
        return x, y, A - np.mean(A[:, m] - sh.flux(x[None, m], y[:, None]))
    return x, y, A - A[:, -1].mean() - loaded_flux(run, sh, x[-1] + 0.5 * dx) + 0.5 * dx * by[:, -1].mean()


def smooth_y(v, dy, axis=-1):
    """Average over 1 d_e along the periodic y."""
    w = max(1, int(0.5 / dy + 0.01))
    return np.mean([np.roll(v, d, axis=axis) for d in range(-w, w + 1)], axis=0)


def ridge(run, sh, i):
    """Flux A along the null line of snapshot i (its maximum over x at every y) and
    where that is; B_y and n_i averaged over y in the frame of the null (every row
    is shifted to its own, so that a bent sheet stays thin); and the width of every
    island, the extent in x of its separatrix at the O-point."""
    x, y, A = flux_function(run, sh, i)
    dx, dy = x[1] - x[0], y[1] - y[0]
    ok = x > run.piston_x(run.times()[i]) + 2.0
    k = np.where(ok)[0][0] + np.argmax(A[:, ok], axis=1)
    j = np.arange(len(y))
    nd = int(3 * max(sh.L, run.di) / dx + 0.01)
    d = np.arange(-nd, nd + 1)
    by, n = (run.f(i, v)[j[:, None], np.clip(k[:, None] + d, 0, len(x) - 1)].mean(axis=0) for v in ("fB2", "fN_2"))
    F, widths = smooth_y(A, dy, axis=0), []
    for o, separatrix in islands(smooth_y(A[j, k], dy)):
        beyond = np.where(F[o] <= separatrix)[0]
        left, right = beyond[beyond <= k[o]], beyond[beyond >= k[o]]
        widths.append(dx * max(right[0] - left[-1] - 1, 0) if len(left) and len(right) else np.nan)
    return {"t": run.times()[i] * run.wci, "y": y, "A": A[j, k], "x0": x[k], "xi": d * dx, "by": sh.sign * by,
            "n": n / run.n_s0, "widths": widths}


def loaded_at(run, i):
    """Where the plasma at every x of snapshot i was loaded, on average over y. The piston
    leaves no ions behind, so those between it and x were between its start and that place."""
    x = run.grid(i)[0]
    if not run.piston:
        return x
    n = run.f(i, "fN_2").mean(axis=0)
    return run.x0 + (np.cumsum(n) - 0.5 * n) / n.sum() * (x[-1] + 0.5 * (x[1] - x[0]) - run.x0)


def null_lines(run, sh, i):
    """The null lines of the two tilted sheets (p = +1, -1) of snapshot i, where the field along
    them in the plane is 0. Points every cell along these lines as they were loaded, X: where a
    point was along x, which is the same in all snapshots. Each null is looked for where the
    shock has moved the plasma to that was on the normal through X: where p A is largest.
    lost: p (A of the loaded null - A) there, the flux the null line has lost [B0 d_e] (nan:
    behind the piston); x, y: where that is; zone: 1 more than MARGIN_DE ahead of the front of
    its row, -1 behind that front and well away from the piston (as in shocked_plasma), else 0.
    islands: for both sheets X of the O-points, their flux above the separatrix and the width of
    that, across the sheet. If the field in the plane does not reverse (setup.clock = 90), the
    null of B_z takes its place, with the flux of B_z on both sides of it, up to the middle
    between two sheets and per length of the sheet; the plasma takes that flux along. There are
    no islands then."""
    in_plane = not math.isnan(sh.null)
    x, y, A = flux_function(run, sh, i) if in_plane else (*run.grid(i)[:2], sh.sign * run.f(i, "fB3"))
    dx, dy, ny, front = x[1] - x[0], y[1] - y[0], len(y), front_rows(run, sh, i)
    t, xl = run.times()[i], loaded_at(run, i)
    xp, edge = run.piston_x(t), x[-1] + 0.5 * dx
    n_X = (round if run.periodic_x else int)((edge - run.x0) / (dx * sh.s))
    X = run.x0 + (np.arange(n_X) + 0.5) * ((edge - run.x0) / n_X if run.periodic_x else dx * sh.s)
    du = sh.D / round(sh.D / dx)
    u = np.arange(0.5 * (du - sh.D), 0.5 * sh.D, du)
    squeeze = np.gradient(sp.smooth(xl, round(SMOOTH_DE / dx)), dx)  # compression along x
    q = dict(t=t * run.wci, X=X, xp=xp, front=np.nanmean(front) if np.isfinite(front).any() else np.nan,
             lost=np.full((2, n_X), np.nan, np.float32), x=np.full((2, n_X), np.nan, np.float32),
             y=np.full((2, n_X), np.nan, np.float32), zone=np.zeros((2, n_X), np.int8), islands=[])
    margin = np.fmin(MARGIN_DE, 0.2 * (q["front"] - xp))
    use = np.flatnonzero(np.interp(X, xl, x) > xp + 2.0)
    for k, p in enumerate((1.0, -1.0)):
        at = X[use, None] + (u - p * np.nan_to_num(sh.null)) * sh.c  # loaded positions (point, u)
        col = (at - x[0]) / dx if run.periodic_x else np.interp(at, xl, np.arange(len(x)))
        row = (((k + 0.5) * sh.D + u - (at - sh.shift) * sh.c) / sh.s - y[0]) / dy
        i0, j0 = np.floor(col).astype(int), np.floor(row).astype(int)
        fx, fy = col - i0, row - j0
        i0, i1 = (np.mod(v, len(x)) if run.periodic_x else np.minimum(v, len(x) - 1) for v in (i0, i0 + 1))
        j0, j1 = np.mod(j0, ny), np.mod(j0 + 1, ny)
        F = p * ((1 - fy) * ((1 - fx) * A[j0, i0] + fx * A[j0, i1]) + fy * ((1 - fx) * A[j1, i0] + fx * A[j1, i1]))
        outside = (at < run.x0) | (at > edge) if not run.periodic_x else np.zeros_like(at, bool)
        if in_plane:
            F += p * sh.lean * sh.along_normal(x[0] + col * dx, y[0] + row * dy)
        else:  # from B_z as loaded: compressed with the plasma it stays as it is per length of the sheet
            b = np.where(outside, 0.0, F / (squeeze[i0] if not run.periodic_x else 1.0) - p * sh.guide_z)
            F = du * (0.5 * b.sum(axis=1, keepdims=True) - np.cumsum(b, axis=1) + 0.5 * b)
        F[outside] = -np.inf
        top, own = np.argmax(F, axis=1), np.arange(len(use))
        line = smooth_line(F[own, top], dx, run.periodic_x)
        q["lost"][k, use] = sh.at_null(k) - line if in_plane else np.where(outside.any(axis=1), np.nan, sh.rev_z * sh.depth(sh.D / 2) / sh.B - line)
        xn, yn = np.mod(col[own, top], len(x)), np.mod(row[own, top], ny)
        q["x"][k, use], q["y"][k, use] = x[0] + xn * dx, y[0] + yn * dy
        off = q["x"][k, use] - np.nan_to_num(front[np.minimum(yn.astype(int), ny - 1)], nan=xp)
        q["zone"][k, use] = np.where(off > MARGIN_DE, 1, np.where((off < 0) & (q["x"][k, use] > xp + margin), -1, 0))
        found = []
        for o, separatrix in islands(line, run.periodic_x) if in_plane else ():
            across = np.mean([F[j % len(F)] for j in range(o - 1, o + 2)], axis=0)
            beyond = np.flatnonzero(~(across > separatrix))
            left, right = beyond[beyond < top[o]], beyond[beyond > top[o]]
            width = du * (right[0] - left[-1] - 1) if len(left) and len(right) else np.nan
            r = np.interp(q["x"][k, use[o]], x, squeeze)
            found.append((X[use[o]], line[o] - separatrix, width / math.hypot(r * sh.c, sh.s)))
        q["islands"].append(np.array(found).reshape(-1, 3))
    return q


def smooth_line(v, step, closed):
    """Average over 1 d_e along a line with points every `step` (shorter at its ends)."""
    w = max(1, int(0.5 / step + 0.01))
    return smooth_y(v, step) if closed else sp.smooth(v, 2 * w + 1)


def reconnected(R):
    """From the ridge() of every snapshot: A(time, y) along the null line, smoothed
    over 1 d_e in y (per-cell noise would add to the next number), the reconnected
    flux max A - min A, and the mode amplitudes of A."""
    y = R[0]["y"]
    A = smooth_y(np.array([q["A"] for q in R]), y[1] - y[0])
    return A, A.max(axis=1) - A.min(axis=1), np.abs(np.fft.rfft(A, axis=1)) * 2 / A.shape[1]


def islands(a, closed=True):
    """The islands along a periodic line with flux function a: for each the index of
    its O-point and the level of its separatrix, a at the higher of the X-points on
    its two sides. X-points are minima more than ISLAND below the maxima around them.
    On a line with two ends (closed = False) an island needs both its X-points inside."""
    if not closed:
        found, ends = islands(np.append(a, 1e9)), (a[0], a[-1])
        return [(o, x) for o, x in found if o < len(a) and x not in ends]
    top = int(np.argmax(a))
    a = np.append(np.roll(a, -top), a[top])
    o, x, ref, down = [0], [], 0, True  # down: looking for a minimum; ref: the extremum so far
    for i, v in enumerate(a):
        if (v < a[ref]) == down and v != a[ref]:
            ref = i
        elif abs(v - a[ref]) > ISLAND:
            (x if down else o).append(ref)
            ref, down = i, not down
    return [((o[m] + top) % (len(a) - 1), max(a[x[m - 1]], a[x[m]])) for m in range(len(x))]


def growth(t, a, lo, hi):
    """Growth rate [Omega_ci] of amplitude a(t) between the levels lo and hi: a
    fit to ln(a) from the last time below lo to the first time above hi, and
    those times. NaNs if a never does that, or within three snapshots."""
    i1 = np.argmax(a > hi)
    below = np.where(a[:i1] < lo)[0]
    if not len(below) or i1 - below[-1] < 3:
        return np.nan, np.nan, np.nan
    i0 = below[-1]
    return np.polyfit(t[i0:i1 + 1], np.log(a[i0:i1 + 1]), 1)[0], t[i0], t[i1]


AGES = (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0)  # [1/Omega_ci] since the front passed


def tearing_tilted(a, run, sh):
    """`tearing` for tilted sheets: each along its own null line, ahead of the front and behind it."""
    if a.control:
        sys.exit("tearing: no --control for tilted sheets, the sheets ahead of the front show how they do without a shock")
    in_plane = not math.isnan(sh.null)
    R = load(a.outdir, a.bpls, "ridge")[2]
    t, front = np.array([q["t"] for q in R]), np.array([q["front"] for q in R])
    # when the front came past the places X (loaded positions: ahead of it the plasma is at rest)
    far = np.maximum.accumulate(np.nan_to_num(front, nan=-np.inf))
    X = max((q["X"] for q in R), key=len)
    passed = np.array([t[np.argmax(far > v)] if far[-1] > v else np.nan for v in X]) if run.piston else np.full(len(X), np.nan)
    places = {"ahead": 1, "behind": -1} if run.piston else {"ahead": 1}  # the zones of null_lines
    flux = {w: np.full((len(R), 2), np.nan) for w in places}  # max A - min A along the null line
    lost_at = {w: np.full((len(R), 2), np.nan) for w in places}  # mean flux lost there
    isl = {w: [] for w in places}  # t, sheet, flux, width and age of every island
    for i, q in enumerate(R):
        age = np.maximum(np.nan_to_num(t[i] - passed[:len(q["X"])]), 0.0)
        for w, zone in places.items():
            for k in (0, 1):
                here = q["zone"][k] == zone
                v = q["lost"][k][here & np.isfinite(q["lost"][k])]
                if len(v) > 10:
                    flux[w][i, k], lost_at[w][i, k] = v.max() - v.min(), v.mean()
                own = np.searchsorted(q["X"], q["islands"][k][:, 0] - 1e-6)
                isl[w] += [(t[i], k, f, width, age[j]) for j, (_, f, width) in zip(own, q["islands"][k]) if here[j]]
    isl = {w: np.array(v).reshape(-1, 5) for w, v in isl.items()}

    lines = [f"# Tearing of tilted sheets: {os.path.basename(run.outdir)}", "",
             f"Sheets tilted by {sh.tilt:g}°, D = {sh.D:.1f} d_e = {sh.D / sh.L:.1f} L apart, L = {sh.L / run.di:g} d_i, n_cs = {sh.n:g} n0, "
             f"Bg = {run.a('setup.Bg', 0.0):g} B0, ppc0 = {run.a('particles.ppc0'):g}, runtime {t[-1]:.1f}/Ω_ci.", "",
             *sh.turned(),
             ("A: flux function along the null line of each sheet [B0 d_e], averaged over 1 d_e. Reconnected flux: max A − min A "
              "along it" + (" (behind the front this also holds what the older parts have lost more by annihilation)" if run.piston else "") +
              f". Islands: with a flux of more than {ISLAND:g} between the O-point and the higher of its two X-points; width: of "
              "that separatrix at the O-point, across the sheet." if in_plane else
              "The field in the plane does not reverse, so the sheets cannot tear in it. Instead of A: the flux of B_z on either side of the "
              "null line of B_z, up to the middle between two sheets, per length of sheet as loaded [B0 d_e], averaged over 1 d_e. It falls by "
              "annihilation only. Uneven: max − min along the null line.") + " p = ±1: the two sheets." +
             (f" Ahead: more than {MARGIN_DE:g} d_e ahead of the front. Behind: from the front to {MARGIN_DE:g} d_e from the piston, or a "
              "fifth of the way if that is less." if run.piston else ""), ""]
    edges = np.linspace(0.0, t[-1], min(5, max(1, len(t) // 3)) + 1)
    rows = []
    for t0, t1 in zip(edges, edges[1:]):
        m, row = (t > t0) & (t <= t1 + 1e-9), [f"{t0:.1f}-{t1:.1f}"]
        for w in places:
            f = flux[w][m]
            s = isl[w][(isl[w][:, 0] > t0) & (isl[w][:, 0] <= t1 + 1e-9)]
            row += [" / ".join(f"{np.nanmean(v):.2f}" if np.isfinite(v).any() else "–" for v in f.T),
                    f"{np.nanmax(f):.2f}" if np.isfinite(f).any() else "–"]
            if in_plane:
                row += [f"{len(s) / m.sum():.1f}"] + ([f"{s[:, 2].mean():.2f}", f"{np.nanmean(s[:, 3]):.1f}"] if len(s) else ["–", "–"])
            else:
                row += [" / ".join(f"{np.nanmean(v):+.2f}" if np.isfinite(v).any() else "–" for v in lost_at[w][m].T)]
        rows.append(row)
    lines += table(["t [1/Ω_ci]"] + [h.format(w + ": " if run.piston else "") for w in places for h in
                    (("{}reconnected flux, mean, p = +1 / −1", "max", "islands", "their mean flux", "mean width [d_e]") if in_plane else
                     ("{}uneven, mean, p = +1 / −1", "max", "flux lost, mean, p = +1 / −1"))], rows)
    if run.piston:
        # every point of a null line by the time since the front passed the plasma there
        rows = []
        for a0, a1 in zip(AGES, AGES[1:]):
            length, lost, top = 0.0, [], 0.0
            for i, q in enumerate(R):
                age = np.maximum(np.nan_to_num(t[i] - passed[:len(q["X"])]), 0.0)
                m = (age >= a0) & (age < a1) & (q["zone"] == -1) & np.isfinite(q["lost"])
                length += m.sum() * (q["X"][1] - q["X"][0]) / sh.s
                lost += [q["lost"][m].mean()] if m.any() else []
                top = max(top, q["lost"][m].max(initial=0.0))
            s = isl["behind"][(isl["behind"][:, 4] >= a0) & (isl["behind"][:, 4] < a1)]
            if length > 0:
                own = [f"{100 * len(s) / length:.2f}"] + ([f"{s[:, 2].mean():.2f}", f"{s[:, 2].max():.2f}", f"{np.nanmean(s[:, 3]):.1f}"] if len(s) else ["–"] * 3)
                rows.append([f"{a0:g}-{a1:g}"] + own * in_plane + [f"{np.mean(lost):+.2f}", f"{top:.2f}"])
        lines += ["", "Behind the front, by the time since it passed. Lost: how far " +
                  ("A has fallen below its loaded value at the null, by reconnection and annihilation." if in_plane else
                   "the flux has fallen below its loaded value, by annihilation."), ""]
        lines += table(["time since [1/Ω_ci]"] + ["islands per 100 d_e of loaded sheet", "their mean flux", "largest", "mean width [d_e]"] * in_plane +
                       ["flux lost at the null, mean", "largest"], rows)
    write(a.out, "tearing", lines)
    plot_tearing_tilted(a, run, sh, R, t, X, flux)


def plot_tearing_tilted(a, run, sh, R, t, X, flux):
    plt = style()
    di = run.di
    idx = sorted({int(np.argmin(np.abs(t - v))) for v in a.times or t[-1] * np.array((0.25, 0.5, 0.75, 1.0))})
    fig = plt.figure(figsize=(14, 12), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=(7.5, 3.6))
    maps = top.subplots(2, len(idx), sharex=True, sharey=True, squeeze=False)
    in_plane = not math.isnan(sh.null)
    near = a.dA * np.array((0.1, 0.5))  # field lines also this close to the null lines
    top_A, low_A = (sh.at_null(0), -sh.at_null(1)) if in_plane else (0.0, 0.0)
    levels = [top_A - near, top_A - np.arange(1, (top_A - low_A) / a.dA) * a.dA, low_A + near]
    period = 2 * sh.D * sh.lean  # of A from one pair of sheets to the next
    levels = np.unique(np.concatenate([v + k * period for v in levels for k in (range(-2, 3) if period else (0,))]))
    for c, i in enumerate(idx):
        if in_plane:
            x, y, A = flux_function(run, sh, i)
            A = A + sh.lean * sh.along_normal(x, y[:, None])
        else:  # no field lines to draw: where B_z changes sign
            (x, y), A = run.grid(i)[:2], sp.smooth2d(run.f(i, "fB3") - sh.guide_z, round(1.0 / (run.grid(i)[0][1] - run.grid(i)[0][0])))
            levels = [0.0]
        m = (x > run.piston_x(run.times()[i])) & (x < (R[i]["front"] + a.half * di if run.piston else np.inf))
        x0 = run.piston_x(run.times()[i]) if run.piston else 0.0
        jz = sh.jfac * (np.gradient(run.f(i, "fB2"), x, axis=1) - np.gradient(run.f(i, "fB1"), y, axis=0))
        second = (1e3 * sp.smooth2d(jz, 2), "diverging", (-a.jmax, a.jmax), r"$J_z$ (from curl B) $[10^{-3}\,q_0 n_0 c]$")
        if not in_plane:
            second = (run.f(i, "fB3"), "diverging", (-4, 4), r"$B_z/B_0$")
        for axis, v, cm, lim, lab in ((maps[0, c], sp.smooth2d(run.f(i, "fN_2") / run.n_s0, 2), "blue", (0, a.nmax), r"$n_i/n_0$ (mean over 2 x 2 cells)"),
                                      (maps[1, c], *second)):
            im = axis.imshow(v[:, m], origin="lower", aspect="equal", interpolation="bilinear", cmap=cmap(cm), vmin=lim[0], vmax=lim[1],
                             extent=[(x[m][0] - x0) / di, (x[m][-1] - x0) / di, y[0] / di, y[-1] / di])
            axis.contour((x[m] - x0) / di, y / di, A[:, m], levels=levels, colors=INK, linewidths=0.4, linestyles="solid")
            axis.set_title(rf"$t\,\Omega_{{ci}}$ = {t[i]:.1f}")
            axis.grid(False)
            if c == len(idx) - 1:
                bar = top.colorbar(im, ax=maps[int(axis is maps[1, c])], pad=0.01, shrink=0.9)
                bar.outline.set_visible(False)
                bar.set_label(lab)
        run._cache.pop(("fields", i), None)
    for axis in maps[:, 0]:
        axis.set_ylabel(r"$y/d_i$")
    for axis in maps[1]:
        axis.set_xlabel(r"$(x - x_p)/d_i$ (from the piston)" if run.piston else r"$x/d_i$")
    ax = bottom.subplots(1, 3)
    lost = np.full((2, len(R), len(X)), np.nan)
    for i, q in enumerate(R):
        lost[:, i, :len(q["X"])] = q["lost"]
    lim = max(1.0, np.nanpercentile(lost, 99.8))
    for axis, v, name in zip(ax, lost, ("+1", "-1")):
        im = axis.imshow(v, origin="lower", aspect="auto", cmap=cmap("blue"), vmin=0, vmax=lim, interpolation="nearest",
                         extent=[X[0] / di, X[-1] / di, t[0], t[-1]])
        axis.plot([q["front"] / di for q in R], t, color=INK, lw=0.9)
        axis.set(xlabel=r"where the sheet was loaded, $x/d_i$", ylabel=r"$t\ [\Omega_{ci}^{-1}]$", xlim=(X[0] / di, X[-1] / di),
                 title=rf"Flux lost at the null of $p = {name}$ $[B_0 d_e]$")
        axis.grid(False)
    bottom.colorbar(im, ax=ax[1], pad=0.02).outline.set_visible(False)
    for w, ls, where in (("ahead", (0, (4, 2)) if run.piston else "-", ", ahead of the front" * run.piston), ("behind", "-", ", behind the front")):
        for k, colour in ((0, BLUE), (1, ORANGE)):
            if w in flux:
                ax[2].semilogy(t, flux[w][:, k], color=colour, ls=ls, label=f"$p = {('+1', '-1')[k]}$" + where)
    ax[2].set(xlabel=r"$t\ [\Omega_{ci}^{-1}]$", title=r"Reconnected flux, max $A$ - min $A$ $[B_0 d_e]$" if in_plane else r"Flux of $B_z$, max - min along the null line $[B_0 d_e]$")
    ax[2].legend()
    path = os.path.join(a.out, "tearing.png")
    fig.savefig(path, dpi=130)
    print(f"wrote {path}")


def cmd_tearing(a):
    run = Run(a.outdir, bpls=a.bpls, units="ion")
    if Sheet(run).tilted:
        return tearing_tilted(a, run, Sheet(run))
    run, sh, P = load(a.outdir, a.bpls)
    if run.dim < 2 or not sh.on:
        sys.exit("tearing: needs a 2D run with a current sheet")
    _, _, R = load(a.outdir, a.bpls, "ridge")
    P, R = P[:len(R)], R[:len(P)]  # a running simulation may have added a snapshot in between
    r = track(run, sh, P)
    t, y, xi = r["t"], R[0]["y"], R[0]["xi"]
    ly = (y[1] - y[0]) * len(y)
    A, dpsi, modes = reconnected(R)
    hit, out = crossing(r, sh)
    ctl = None
    if a.control:
        _, _, C = load(a.control, a.bpls, "ridge")
        ctl = (np.array([q["t"] for q in C]), *reconnected(C)[1:])
    get = lambda key: np.array([q[key] for q in R])  # noqa: E731
    bend, by = np.std(get("x0"), axis=1), get("by")
    n_isl = np.array([len(q["widths"]) for q in R])
    width = np.array([np.nanmean(q["widths"]) if q["widths"] else np.nan for q in R])
    early, on = t < hit - 0.5, t >= hit
    w0, w = (half_width(xi, by[m].mean(axis=0), 0.0, 3 * sh.L) for m in (early, np.abs(t - out) < 0.15))
    lines = [f"# Tearing of the swept-up sheet: {os.path.basename(run.outdir)}", "",
             f"2D, L_y = {ly:g} d_e = {ly / run.di:g} d_i, x_cs = {sh.x / run.di:g} d_i, L = {sh.L / run.di:g} d_i, "
             f"ppc0 = {run.a('particles.ppc0'):g}, runtime {t[-1]:.1f}/Ω_ci. Shock front in the sheet (± 2 L) "
             f"from t = {hit:.2f} to {out:.2f}/Ω_ci. Half-width w of the mean B_y in the frame of the null: "
             f"{w0:.2f} d_e before, {w:.2f} d_e when the front leaves the sheet.", "",
             "A: flux function along the null line [B0 d_e], averaged over 1 d_e along y. Annihilation lowers it along the "
             "whole line, reconnection at the X-points only. Reconnected flux: max A − min A along the line, the highest "
             f"O-point against the deepest X-point. Islands: with a flux of more than {ISLAND:g} between the O-point and the "
             "higher of its two X-points; width: extent in x of that separatrix at the O-point, mean over the islands.", ""]
    rows = []
    edges = np.linspace(out, t[-1], max(1, min(4, int(t[-1] - out))) + 1)  # after the crossing: up to 4 parts
    parts = [(f"before (t < {hit - 0.5:.1f})", early),
             (f"front in the sheet ({hit:.1f}-{out:.1f})", on & (t < out))]
    parts += [(f"{t0:.1f}-{t1:.1f}", (t >= t0) & ((t < t1) | (t1 == t[-1]))) for t0, t1 in zip(edges, edges[1:])]
    parts = [(lab, m) for lab, m in parts if m.any()]
    for lab, m in parts:
        rows.append([lab, f"{dpsi[m].mean():.2f}", f"{dpsi[m].max():.2f}"])
        if ctl:
            c = (ctl[0] >= t[m][0]) & (ctl[0] <= t[m][-1])
            rows[-1].append(f"{ctl[1][c].mean():.2f}" if c.any() else "–")
        rows[-1] += [f"{n_isl[m].mean():.1f}", f"{np.nanmean(width[m]):.1f}", f"{A[m].max(axis=1).mean():+.2f}",
                     f"{bend[m].mean():.2f}"]
    lines += table(["t [1/Ω_ci]", "reconnected flux, mean", "max"] + ["control, mean"] * bool(ctl) +
                   ["islands, mean number", "their mean width [d_e]", "A at the highest O-point",
                    "bend of the null line, rms [d_e]"], rows)

    rows, last = [], parts[-1][1]
    for k in range(1, max(1, int(2.0 * ly / (2 * np.pi * w))) + 1):
        before = modes[t < hit, k].mean()
        g, t0, t1 = growth(t[on], modes[on, k], 2 * before, 0.5 * modes[on, k].max())
        rows.append((k, f"{ly / k / run.di:.2f}", f"{2 * np.pi * k / ly * w:.2f}", f"{before:.3f}",
                     f"{modes[last, k].mean():.3f}",
                     *((f"{g:.1f}", f"{t0:.2f}-{t1:.2f}") if np.isfinite(g) else ("–", "–"))))
    lines += ["", f"Modes of A along the null line up to kw = 2, amplitudes in B0 d_e (kw: with w = {w:.2f} d_e; growth: "
              "fit after the front arrives, between twice the mode's level before that and half its maximum):", ""]
    lines += table(("m", "λ [d_i]", "kw", "before", f"t = {parts[-1][0]}", "growth rate [Ω_ci]", "over t ="), rows)

    # do the ripples of the shock front foretell the islands?
    i, late = (int(np.argmin(np.abs(t - v))) for v in (hit, out + 0.5))
    x = run.grid(i)[0]
    ripple = run.f(i, "fN_2")[:, (x > r["xs"][i] - 8.0) & (x < r["xs"][i])].mean(axis=1) / run.n_s0
    run._cache.pop(("fields", i), None)
    c = np.array([np.corrcoef(np.roll(smooth_y(ripple, y[1] - y[0]), k), A[late])[0, 1] for k in range(len(y))])
    shifted = c[np.minimum(y - y[0], y[-1] + y[1] - y[0] - y) > 3.0]  # by more than 3 d_e
    lines += ["", f"Ripples of the front: density in the 8 d_e behind it when it reaches the sheet (t = {t[i]:.2f}) against "
              f"A along the null at t = {t[late]:.2f}: correlation {c[0]:+.2f} along y (negative: X-points at the dense "
              f"spots). With one of them shifted along y by more than 3 d_e: {shifted.min():+.2f} to {shifted.max():+.2f}, "
              f"rms {np.sqrt(np.mean(shifted ** 2)):.2f}."]

    k, nr = np.arange(len(t)), max(1, round(0.25 / (t[1] - t[0])))
    k0, k1 = np.maximum(k - nr, 0), np.minimum(k + nr, len(t) - 1)
    rate = (dpsi[k1] - dpsi[k0]) / (t[k1] - t[k0]) * run.wci  # [B0 c]
    k = np.where(on)[0][np.argmax(rate[on])]
    m = np.abs(t - t[k]) < 0.15
    beside = (np.abs(xi) > run.di) & (np.abs(xi) < 2 * run.di)
    B, n = (np.abs(v[m].mean(axis=0))[beside].mean() for v in (by, get("n")))
    lines += ["", f"Fastest reconnection (d/dt of the reconnected flux, over {t[k1[k]] - t[k0[k]]:.1f}/Ω_ci): "
              f"{1e3 * rate[k]:.1f}e-3 B0 c at t = {t[k]:.2f}/Ω_ci = "
              f"{rate[k] / (run.vA / run.bmag * B ** 2 / math.sqrt(n)):.2f} v_A B, with the mean field and density 1 to 2 d_i "
              f"from the null on either side: B = {B:.1f} B0, n_i = {n:.1f} n0."]
    write(a.out, "tearing", lines)
    plot_tearing(a, run, sh, R, t, y, ly, A, dpsi, modes, w, ctl, hit, out)


def plot_tearing(a, run, sh, R, t, y, ly, A, dpsi, modes, w, ctl, hit, out):
    plt = style()
    di = run.di
    times = a.times or (hit - 0.3, out, 0.5 * (out + t[-1]), t[-1])
    idx = [int(np.argmin(np.abs(t - v))) for v in times]
    h = 12.0 / len(idx) * ly / (2 * a.half * di) + 0.5  # height of a row of maps
    fig = plt.figure(figsize=(13.5, 2 * h + 4.0), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=(2 * h + 0.4, 3.6))
    maps = top.subplots(2, len(idx), sharex=True, sharey=True, squeeze=False)
    lines = a.dA * np.append(np.arange(30, 0, -1), (0.5, 0.1))  # below the largest A
    top.supxlabel(f"Field lines every {a.dA:g} $B_0 d_e$ from the O-point with the largest $A$, and at "
                  f"{0.1 * a.dA:g} and {0.5 * a.dA:g} $B_0 d_e$ from it", x=0.02, ha="left", fontsize=9, color=INK2)
    for c, i in enumerate(idx):
        x, yy, F = flux_function(run, sh, i)
        X = (x - np.mean(R[i]["x0"])) / di
        m = np.abs(X) < a.half
        jz = sh.jfac * (np.gradient(run.f(i, "fB2"), x, axis=1) - np.gradient(run.f(i, "fB1"), yy, axis=0))
        n = run.f(i, "fN_2") / run.n_s0
        n = 0.25 * (n + np.roll(n, 1, 0) + np.roll(n, 1, 1) + np.roll(n, (1, 1), (0, 1)))  # less particle noise
        for axis, v, cm, lim, lab in (
                (maps[0, c], n, "blue", (0, a.nmax), r"$n_i/n_0$ (mean over 2 x 2 cells)"),
                (maps[1, c], 1e3 * jz, "diverging", (-a.jmax, a.jmax), r"$J_z$ (from curl B) $[10^{-3}\,q_0 n_0 c]$")):
            im = axis.imshow(v[:, m], origin="lower", aspect="equal", interpolation="bilinear", cmap=cmap(cm),
                             vmin=lim[0], vmax=lim[1], extent=[X[m][0], X[m][-1], yy[0] / di, yy[-1] / di])
            axis.contour(X[m], yy / di, F[:, m], levels=R[i]["A"].max() - lines, colors=INK, linewidths=0.5,
                         linestyles="solid")
            axis.set_title(rf"$t\,\Omega_{{ci}}$ = {t[i]:.1f}")
            axis.grid(False)
            if c == len(idx) - 1:
                bar = top.colorbar(im, ax=maps[int(axis is maps[1, c])], pad=0.01, shrink=0.9)
                bar.outline.set_visible(False)
                bar.set_label(lab)
        run._cache.pop(("fields", i), None)
    for axis in maps[:, 0]:
        axis.set_ylabel(r"$y/d_i$")
    for axis in maps[1]:
        axis.set_xlabel(r"$(x - \langle x_{null}\rangle)/d_i$")
    ax = bottom.subplots(1, 3)
    for axis in ax[1:]:
        axis.axvspan(hit, out, color=GRID, alpha=0.7, lw=0)
    D = A - A.mean(axis=1, keepdims=True)
    lim = np.percentile(np.abs(D), 99.5)
    im = ax[0].imshow(D.T, origin="lower", aspect="auto", cmap=cmap("diverging"), vmin=-lim, vmax=lim,
                      extent=[t[0], t[-1], y[0] / di, y[-1] / di], interpolation="nearest")
    bottom.colorbar(im, ax=ax[0], pad=0.02).outline.set_visible(False)
    ax[0].set(ylabel=r"$y/d_i$", title=r"$A - \langle A\rangle_y$ along the null $[B_0 d_e]$")
    ax[0].grid(False)
    ks = sorted({1, *(max(1, round(v * ly / (2 * np.pi * w))) for v in (0.5, 1.0, 1.5))})  # box, kw = 0.5, 1, 1.5
    for k, c in zip(ks, TIMES[::-1]):  # (nothing has grown yet at t = 0)
        ax[1].semilogy(t[1:], modes[1:, k], color=c, label=rf"$\lambda$ = {ly / k / di:.1f} $d_i$")
    ax[1].set(title=r"Modes of $A$ along the null $[B_0 d_e]$")
    ax[1].legend(ncol=2)
    ax[2].semilogy(t[1:], dpsi[1:], color=BLUE, label="with the shock")
    if ctl:
        ax[2].semilogy(ctl[0][1:], ctl[1][1:], color=ORANGE, label="same sheet, no piston")
    ax[2].set(title=r"Reconnected flux $[B_0 d_e]$")
    ax[2].legend()
    for axis in ax:
        axis.set_xlabel(r"$t\ [\Omega_{ci}^{-1}]$")
    path = os.path.join(a.out, "tearing.png")
    fig.savefig(path, dpi=130)
    print(f"wrote {path}")


# --------------------------------------------------------------------------- #
#  The points where tilted sheets meet the front                              #
# --------------------------------------------------------------------------- #

PLACES = 11  # bins along the front in the tables; the middle one holds the crossing point
FINE = 4  # bins along y of the maps, for each of those
REACH_DI, BIN_DI = 10.0, 0.2  # [d_i] the maps go this far from the front; size of their bins along x
BEHIND_DI = (1.0, 6.0)  # [d_i] the tables average the plasma this far behind the front of its row
BLOCK = 2.0  # [1/Omega_ci] errors: from the scatter between blocks of this length
ENERGETIC = 10.0  # [E_p]
SUMS = ("cells", "n2", "n1", "B", "Bx", "By", "Bz", "Vx", "Vy", "Vz", "T2", "T1", "Jz")  # V weighted with n2, T with n


def short_way(v, ly):
    """The distance v along the periodic y, the short way round."""
    return v - ly * np.round(v / ly)


def height(run):
    y0, y1 = np.ravel(run.attrs["grid.extent"])[2:4]
    return float(y0), float(y1 - y0)


def crossing_points(run, sh, P, R=None):
    """For every snapshot the mean front and the y where each sheet (p = +1, -1) meets the
    front (nan: it does not), and how far its null line is from its loaded place there, along
    the normal. The null line is followed from upstream to the first point that is not ahead
    of the front of its row. P, R: the snapshots of shocked_plasma() and null_lines(). Without
    R, in a run without sheets: the straight lines where the sheets would be."""
    y0, ly = height(run)
    points, off = np.full((len(P), 3), np.nan), np.full((len(P), 2), np.nan)
    for i, p in enumerate(P):
        front = p["front"]
        if not np.isfinite(front).any():
            continue
        points[i, 0] = np.nanmean(front)
        for k in (0, 1):
            if R is None:
                x = p["x"]
                y = y0 + np.mod(((k + 0.5) * sh.D - (x - sh.shift) * sh.c) / sh.s - y0, ly)
            else:
                known = np.isfinite(R[i]["x"][k])
                x, y = R[i]["x"][k][known].astype(float), R[i]["y"][k][known].astype(float)
            ahead = x - front[np.clip(((y - y0) / ly * len(front)).astype(int), 0, len(front) - 1)]
            j = np.flatnonzero(~(ahead > 0))
            if len(j) and j[-1] < len(x) - 1:
                j = j[-1]
                w = ahead[j] / (ahead[j] - ahead[j + 1])
                points[i, k + 1] = y0 + np.mod(y[j] + w * short_way(y[j + 1] - y[j], ly) - y0, ly)
                off[i, k] = sh.nearest(x[j] + w * (x[j + 1] - x[j]), points[i, k + 1])[0] - (1 - 2 * k) * np.nan_to_num(sh.null)
    return points, off


def unwrapped(run, sh, points):
    """The crossing points as functions of time without jumps of L_y: a plane sheet and a
    plane front would meet at y = const - (front) cot(tilt)."""
    ly, cot = height(run)[1], sh.c / sh.s
    Y = np.full((len(points), 2), np.nan)
    for k in (0, 1):
        m = np.isfinite(points[:, k + 1])
        rest = points[m, k + 1] + cot * points[m, 0]
        if len(rest):
            Y[m, k] = np.cumsum(np.r_[rest[0], short_way(np.diff(rest), ly)]) - cot * points[m, 0]
    return Y


def places(y, points, ly, n):
    """For every y the sheet whose crossing point (the last axis of points) is nearest, and the
    bin of its distance from it, n bins over L_y / 2."""
    d = short_way(np.asarray(y)[..., None] - points, ly)
    k = np.argmin(np.abs(d), axis=-1)
    d = np.take_along_axis(d, k[..., None], axis=-1)[..., 0]
    return k, np.clip(((d / (0.5 * ly) + 0.5) * n).astype(int), 0, n - 1)


def around_crossings(run, sh, i, points):
    """Snapshot i around its crossing points, for each sheet: sums of SUMS over the cells in
    bins of y - (nearest crossing point) and x - (mean front) (`maps`), the same for the
    plasma BEHIND_DI behind the front of its row (`behind`), and the front of the rows less
    its mean (`front`, in `rows` rows). B_x, B_y, V_z and J_z times p: the two sheets are
    mirror images of each other (z -> -z). With setup.clock they are not: J_z is then the
    current along that of the sheet, and the rest stays as it is."""
    n_y, n_x = PLACES * FINE, 2 * round(REACH_DI / BIN_DI)
    q = dict(t=run.times()[i] * run.wci, maps=np.zeros((2, n_y, n_x, len(SUMS)), np.float32),
             behind=np.zeros((2, n_y, len(SUMS))), front=np.zeros((2, n_y)), rows=np.zeros((2, n_y)))
    if not np.isfinite(points).all():
        return q
    x, y = run.grid(i)[:2]
    front, ly = front_rows(run, sh, i), height(run)[1]
    k, row = places(y, points[1:], ly, n_y)
    good = np.isfinite(front)
    np.add.at(q["rows"], (k[good], row[good]), 1)
    np.add.at(q["front"], (k[good], row[good]), front[good] - points[0])

    near = np.flatnonzero(np.abs(x - points[0]) < (REACH_DI + 2 * BEHIND_DI[1]) * run.di)
    use = slice(near[0], near[-1] + 1)
    for s in (1, 2):  # bpls takes at most ~10 names per call
        run.raw("fields", i, [f"fN_{s}"] + [f"fV{c}_{s}" for c in (1, 2, 3)] + [f"fT{c}{c}_{s}" for c in (1, 2, 3)])
    b = {c: run.f(i, f"fB{c}") for c in (1, 2, 3)}
    v = dict(cells=np.ones((len(y), len(x[use]))), B=np.sqrt(b[1] ** 2 + b[2] ** 2 + b[3] ** 2)[:, use],
             Bx=b[1][:, use], By=b[2][:, use], Bz=b[3][:, use],
             Jz=sh.jfac * (np.gradient(b[2], x, axis=1) - (np.roll(b[1], -1, axis=0) - np.roll(b[1], 1, axis=0)) / (2 * (y[1] - y[0])))[:, use])
    for s in (1, 2):
        n, V = run.f(i, f"fN_{s}")[:, use], [run.f(i, f"fV{c}_{s}")[:, use] for c in (1, 2, 3)]
        count = np.maximum(n * float(run.a("particles.ppc0")), 2.0)  # particles in the cell
        P = sum(run.f(i, f"fT{c}{c}_{s}")[:, use] - run.species[s][1] * n * V[c - 1] ** 2 for c in (1, 2, 3))
        v[f"n{s}"], v[f"T{s}"] = n / run.n_s0, P * count / (count - 1) / 3 / run.n_s0 / run.T0(s)
        if s == 2:
            v.update({f"V{a}": v["n2"] * V[c] / run.vp for c, a in enumerate("xyz")})
    if sh.on and sh.clock:
        along = np.gradient(b[3], x, axis=1) * -sh.c - (np.roll(b[3], -1, axis=0) - np.roll(b[3], 1, axis=0)) / (2 * (y[1] - y[0])) * sh.s
        v["Jz"] = math.cos(sh.clock) * v["Jz"] - math.sin(sh.clock) * sh.jfac * along[:, use]
    if sh.on:
        for name in ("Bx", "By", "Vz", "Jz") if sh.mirrored else ("Jz",):
            v[name] = v[name] * np.where(k == 0, 1.0, -1.0)[:, None]
    column = np.floor((x[use] - points[0]) / (BIN_DI * run.di) + n_x // 2).astype(int)
    lag = (front[:, None] - x[use]) / run.di
    inside, behind = (column >= 0) & (column < n_x), (lag > BEHIND_DI[0]) & (lag < BEHIND_DI[1])
    place = k * n_y + row
    at = (place[:, None] * n_x + column)[:, inside].ravel()
    own = np.broadcast_to(place[:, None], behind.shape)[behind]
    for c, name in enumerate(SUMS):
        q["maps"][..., c] = np.bincount(at, v[name][:, inside].ravel(), 2 * n_y * n_x).reshape(2, n_y, n_x)
        q["behind"][..., c] = np.bincount(own, v[name][behind], 2 * n_y).reshape(2, n_y)
    return q


def ratio(num, den):
    """num / den, both summed over the blocks (the first axis): in every bin (the second), in all
    of them together, and the chi^2 per degree of freedom of the bins against that, about 1 if
    they only scatter by their errors. Errors: from leaving out one block at a time; those of
    the bins are of their difference from all together, so that what changes with time in all
    bins alike does not count."""
    n, N, D = len(num), num.sum(axis=0), den.sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        each, total = (N - num) / (D - den), (N - num).sum(axis=1) / (D - den).sum(axis=1)
        v, err = N / D, spread(each - total[:, None])
        m = np.isfinite(v) & (err > 0)
        # (n - 3) / (n - 1): the errors are themselves known from n blocks only
        chi2 = (((v - N.sum() / D.sum())[m] / err[m]) ** 2).sum() / (m.sum() - 1) * (n - 3) / (n - 1) if m.sum() > 1 and n > 3 else np.nan
        return v, err, N.sum() / D.sum(), spread(total), chi2


def spread(each):
    """The error of a value from its values without each block (the jackknife)."""
    return np.sqrt((len(each) - 1) / len(each) * ((each - each.mean(axis=0)) ** 2).sum(axis=0))


def weight(name):
    """What the mean of a quantity of SUMS is weighted with."""
    return "cells" if name in ("n2", "n1", "B", "Bx", "By", "Bz", "Jz") else "n1" if name == "T1" else "n2"


def first_meetings(run, r, t, Y, tform):
    """The ions of the group shock of acceleration.py that first met the front after tform:
    the time, sheet and bin (of PLACES) of the nearest crossing point, and whether the ion has left the
    front upstream once, twice and three times, and has reached ENERGETIC in the frames of the
    upstream plasma and the shock."""
    c, ions = r["crossings"], r["ions"]
    y0, ly = height(run)
    n_out = np.bincount(c["who"][c["out"]], minlength=len(ions))
    first = c[np.r_[True, c["who"][1:] != c["who"][:-1]][:len(c)]]  # sorted by ion and time
    first = first[~first["out"] & (ions["group"][first["who"]] == 0) & (first["t"] * run.wci >= tform)]
    at = np.stack([np.interp(first["t"], t / run.wci, Y[:, k]) for k in (0, 1)], axis=-1)
    k, place = places(y0 + first["y"] * ly, at, ly, PLACES)
    who = first["who"]
    return dict(t=first["t"] * run.wci, sheet=k, place=place,
                did=np.array([n_out[who] >= n for n in (1, 2, 3)] + [ions["top"][who, f] > ENERGETIC for f in (0, 1)]))


def energetic_map(run, r, t, points, Y, tform):
    """Density of the ions (group shock) above ENERGETIC in the upstream frame, in the bins of
    the maps of around_crossings [n0]."""
    n_y, n_x, total, outputs = PLACES * FINE, 2 * round(REACH_DI / BIN_DI), 0.0, 0
    y0, ly = height(run)
    track = r["track"]
    for o in r["outs"]:
        if o["t"] * run.wci < tform:
            continue
        m = o["E"][0] > ENERGETIC
        m &= o.get("group", np.zeros(len(m), np.int8)) == 0
        rows = np.array([np.interp(o["t"], track["t"], line) for line in track["front"].T])  # the front then
        x = o["d"][m] * run.di + rows[np.minimum((o["y"][m] * len(rows)).astype(int), len(rows) - 1)] - rows.mean()
        at = np.array([np.interp(o["t"] * run.wci, t, Y[:, k]) for k in (0, 1)])
        k, place = places(y0 + o["y"][m] * ly, at, ly, n_y)
        column = np.floor(x / (BIN_DI * run.di) + n_x // 2).astype(int)
        ok = (column >= 0) & (column < n_x)
        total = total + np.bincount(((k * n_y + place) * n_x + column)[ok], minlength=2 * n_y * n_x).reshape(2, n_y, n_x)
        outputs += 1
    cells = BIN_DI * run.di * 0.5 * ly / n_y / r["m"]["dx"] ** 2  # in a bin of one sheet
    return total * r["m"]["stride"] / (0.5 * r["m"]["ppc"] * cells * max(outputs, 1))


def read_crossing(outdir, a, tilt=None):
    """All that `crossing` needs of a run; tilt: of imaginary sheets, in a run without."""
    P = load(outdir, a.bpls, "front")[2]
    R = load(outdir, a.bpls, "ridge")[2] if tilt is None else None
    run = Run(outdir, bpls=a.bpls, units="ion")
    sh = Sheet(run, tilt)
    points, off = crossing_points(run, sh, P, R)
    run, sh, Q = load(outdir, a.bpls, "crossing", tilt, points)
    t, Y = np.array([p["t"] for p in P]), unwrapped(run, sh, points)
    late = t >= a.tform
    good = late & np.isfinite(points).all(axis=1)
    if good.sum() < 2:
        sys.exit(f"{outdir}: no crossing points after t = {a.tform:g}/Omega_ci (--tform)")
    blocks = max(3, round((t[-1] - a.tform) / BLOCK))
    block = lambda v: np.clip(((v - a.tform) / (t[-1] - a.tform) * blocks).astype(int), 0, blocks - 1)  # noqa: E731
    out = dict(run=run, sh=sh, t=t, points=points, Y=Y, off=off, late=late, blocks=blocks, ions=None, energetic=None)

    def add_up(v, when, shape):  # sums over every block and sheet, in the bins of the tables
        total = np.zeros((blocks, 2, PLACES) + shape)
        np.add.at(total, when, v)
        return total

    use = np.flatnonzero(good)
    coarse = lambda v: v.reshape((2, PLACES, FINE) + v.shape[2:]).sum(axis=2)  # noqa: E731
    out["maps"] = np.sum([Q[i]["maps"] for i in use], axis=0, dtype=float)
    out["front"] = np.sum([[Q[i]["front"], Q[i]["rows"]] for i in use], axis=0)
    for name, shape in (("behind", (len(SUMS),)), ("front", ()), ("rows", ())):
        out[f"{name} by block"] = add_up(np.array([coarse(Q[i][name]) for i in use]), block(t[use]), shape)

    if run.files["particles"]:
        import acceleration
        with ProcessPoolExecutor(4) as pool:
            r = acceleration.load(os.path.abspath(outdir), pool, None, with_y=True)
        known = np.isfinite(Y).all(axis=1)
        out["energetic"] = energetic_map(run, r, t[known], points[known], Y[known], a.tform)
        out["followed"] = r["followed"]
        if r["followed"]:
            f = first_meetings(run, r, t[known], Y[known], a.tform)
            counts = np.zeros((1 + len(f["did"]), blocks, 2, PLACES))
            at = (block(f["t"]), f["sheet"], f["place"])
            for c, did in enumerate((np.ones(len(f["t"]), bool), *f["did"])):
                np.add.at(counts[c], tuple(v[did] for v in at), 1)
            out["ions"] = counts
        del r
    return out


def by_place(C, sheets):
    """The columns of the tables of cmd_crossing for the sheets given, as (name, ratio()): first
    those of the fields, then those of the ions."""
    both = lambda num, den: ratio(*(v[:, sheets].reshape(-1, PLACES) for v in (num, den)))  # noqa: E731
    di, own = C["run"].di, {name: C["behind by block"][..., c] for c, name in enumerate(SUMS)}
    fields = [("front less its mean [d_i]", both(C["front by block"] / di, C["rows by block"]))]
    fields += [(lab, both(own[key], own[weight(key)])) for key, lab in
               (("n2", "n_i / n0"), ("B", "B / B0"), ("Vx", "V_x / v_p"), ("Vy", "V_y / v_p"), ("Vz", "V_z / v_p"), ("T2", "T_i / T0"), ("T1", "T_e / T0"))]
    ions = []
    if C["ions"] is not None:
        ions = [(lab, both(100 * C["ions"][c], C["ions"][0])) for c, lab in
                enumerate(("left the front upstream [%]", "twice or more [%]", "three times or more [%]",
                           f"above {ENERGETIC:g} E_p [%]", f"above {ENERGETIC:g} E_p, shock frame [%]"), 1)]
    return fields, ions


def crossing_tables(C, sheets):
    """by_place() as two markdown tables: a row for every bin, for all together, and for chi^2."""
    fields, ions = by_place(C, sheets)
    d = (np.arange(PLACES) + 0.5 - PLACES / 2) * 0.5 * height(C["run"])[1] / PLACES / C["run"].di
    out = []
    for columns in (fields, ions):
        if not columns:
            continue
        number = [f"{n:.0f}" for n in C["ions"][0][:, sheets].sum(axis=(0, 1))] if columns is ions else None
        digits = 1 if columns is ions else 2
        pm = lambda v, e: f"{v:.{digits}f} ± {e:.{digits}f}"  # noqa: E731
        rows = [[f"{d[j]:+.1f}"] + ([number[j]] if number else []) + [pm(v[j], e[j]) for _, (v, e, *_) in columns] for j in range(PLACES)]
        rows.append(["all"] + ([f"{C['ions'][0][:, sheets].sum():.0f}"] if number else []) + [pm(v, e) for _, (_, _, v, e, _) in columns])
        rows.append(["χ²"] + ([""] if number else []) + [f"{chi2:.1f}" for *_, (*_, chi2) in columns])
        out.append(table(["distance along y [d_i]"] + (["ions"] if number else []) + [name for name, _ in columns], rows))
    return out


def cmd_crossing(a):
    run = Run(a.outdir, bpls=a.bpls, units="ion")
    sh = Sheet(run)
    if not (sh.tilted and run.piston):
        sys.exit("crossing: needs a run with tilted sheets and a piston")
    runs = [("with the sheets", read_crossing(a.outdir, a))]
    if a.control:
        if Sheet(Run(a.control, bpls=a.bpls, units="ion")).on:
            sys.exit("crossing: --control takes a run without sheets")
        runs.append(("control: no sheets, where they would meet the front", read_crossing(a.control, a, sh.tilt)))
    C = runs[0][1]
    t, late = C["t"], C["late"]
    groups = [("", [0, 1])] if sh.mirrored else [("p = +1", [0]), ("p = −1", [1])]

    lines = [f"# Where the sheets meet the front: {os.path.basename(run.outdir)}", "",
             f"Sheets tilted by {sh.tilt:g}°, D = {sh.D:.1f} d_e apart, L = {sh.L / run.di:g} d_i, n_cs = {sh.n:g} n0, Bg = {run.a('setup.Bg', 0.0):g} B0, "
             f"ppc0 = {run.a('particles.ppc0'):g}. Outputs from t = {a.tform:g}/Ω_ci on, to {t[-1]:.1f}.", "", *sh.turned()]
    rows = []
    for name, c in runs:
        m = c["late"]
        v_front = np.polyfit(c["t"][m], c["points"][m, 0], 1)[0]
        for k in (0, 1):
            g = m & np.isfinite(c["Y"][:, k])
            slope = np.polyfit(c["t"][g], c["Y"][g, k], 1)[0] if g.sum() > 2 else np.nan
            rows.append([name.split(":")[0], ("+1", "−1")[k], f"{g.sum()} of {m.sum()}", f"{slope * run.wci / run.vp:.3f}",
                         f"{-v_front * sh.c / sh.s * run.wci / run.vp:.3f}", f"{np.nanstd(c['off'][m, k]):.2f}, {np.nanmax(np.abs(c['off'][m, k])):.2f}"])
    lines += table(["", "sheet p", "outputs with a crossing point", "its speed along y [v_p]", "−(speed of the front) cot(tilt)",
                    "null from its loaded place there, rms and largest [d_e]"], rows)
    lines += ["", f"Crossing point: where the null line of a sheet, followed from upstream, reaches the front of its row (`shock`). Distances along y are from the "
              f"nearest one. Fields: {BEHIND_DI[0]:g} to {BEHIND_DI[1]:g} d_i behind the front of each row." +
              (" B_x, B_y, V_z and J_z of the sheet with p = −1 are turned around: the two are mirror images (z → −z)." if sh.mirrored else
               " The two sheets are no mirror images of each other, so each has its own tables.") +
              f" Errors: from the scatter between {C['blocks']} blocks of time" + (" and the two sheets" if sh.mirrored else "") + "; those of the bins are of their "
              "difference from all together. χ² of that difference, per degree of freedom: about 1 where the bins differ only by their errors.", ""]
    if C["ions"] is not None:
        lines += ["Ions: those of the group shock (`acceleration.py`), by where they first met the front, and the share of them that later left it upstream, and that "
                  f"reached {ENERGETIC:g} E_p in the upstream frame or in that of the shock. Those that met it late have had less time.", ""]
    elif C["energetic"] is not None:
        lines += ["The ions have no number or no label: they are not followed.", ""]
    for name, c in runs:
        for label, sheets in groups:
            for part in crossing_tables(c, sheets):
                lines += [f"{name[0].upper() + name[1:]}{', ' * bool(label)}{label}:", ""] + part + [""]
    write(a.out, "crossing", lines)
    for label, sheets in groups:
        plot_crossing(a, runs, sheets, label)


def plot_crossing(a, runs, sheets, label):
    plt = style()
    C = runs[0][1]
    run, sh, di = C["run"], C["sh"], C["run"].di
    half = 0.25 * height(run)[1] / di
    own = {name: C["maps"][sheets, ..., c].sum(axis=0) for c, name in enumerate(SUMS)}
    sign = "p" * sh.mirrored
    maps = [("n2", "$n_i/n_0$", "blue", (0, 5)), ("B", "$|B|/B_0$", "blue", (0, 3)), ("Vx", "$V_x/v_p$", "blue", (0, 1.2)),
            ("Vz", f"${sign}V_z/v_p$", "diverging", (-0.3, 0.3)), ("T2", "$T_i/T_0$", "blue", None), ("T1", "$T_e/T_0$", "blue", None),
            ("Jz", (f"${sign}J_z$" if sh.mirrored else "$J$ along that of the sheet") + " $[10^{-3}\\,q_0 n_0 c]$", "diverging", (-20, 20)), ("E", f"ions above {ENERGETIC:g} $E_p$ $[10^{{-3}}\\,n_0]$", "blue", None)]
    fig = plt.figure(figsize=(14, 13), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=(8.5, 4))
    axes = top.subplots(2, 4, sharex=True, sharey=True)
    y = (np.arange(PLACES * FINE) + 0.5) / (PLACES * FINE) * 2 * half - half
    line = C["front"][0][sheets].sum(axis=0) / np.maximum(C["front"][1][sheets].sum(axis=0), 1) / di
    for ax, (key, name, cm, lim) in zip(axes.flat, maps):
        if key == "E":
            v = 1e3 * C["energetic"][sheets].mean(axis=0) if C["energetic"] is not None else np.full((len(y), C["maps"].shape[2]), np.nan)
        else:
            v = own[key] / np.maximum(own[weight(key)], 1e-30) * (1e3 if key == "Jz" else 1.0)
        v = np.where(own["cells"] > 0, v, np.nan)
        lim = lim or (0, max(np.nanpercentile(v, 99.5), 1e-3) if np.isfinite(v).any() else 1)
        im = ax.imshow(v, origin="lower", aspect="auto", interpolation="nearest", cmap=cmap(cm), vmin=lim[0], vmax=lim[1], extent=[-REACH_DI, REACH_DI, -half, half])
        ax.plot(line, y, color=INK, lw=1.0)
        if sh.tilt < 90:
            far = min(REACH_DI, half * sh.s / sh.c)
            ax.plot([0, far], [0, -far * sh.c / sh.s], color=INK, lw=0.9, ls=(0, (4, 3)))
        else:
            ax.plot([0, REACH_DI], [0, 0], color=INK, lw=0.9, ls=(0, (4, 3)))
        ax.set_title(name)
        ax.grid(False)
        top.colorbar(im, ax=ax, pad=0.02).outline.set_visible(False)
    for ax in axes[1]:
        ax.set_xlabel(r"$x - x_{front}$ $[d_i]$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$y - y_{cross}$ $[d_i]$")
    top.suptitle(f"{os.path.basename(run.outdir)}" + f", sheet {label}" * bool(label) +
                 r": mean around the crossing points (line: front, dashed: null line as loaded)", x=0.01, ha="left", fontsize=11)
    ax = bottom.subplots(1, 3)
    for (_, c), ls, name in zip(runs, ("-", (0, (4, 2))), ("", ", no sheets")):
        fields, ions = by_place(c, sheets)
        d = (np.arange(PLACES) + 0.5 - PLACES / 2) * 0.5 * height(c["run"])[1] / PLACES / c["run"].di
        fields = dict((lab.split(" ")[0], v) for lab, v in fields)
        for axis, curves in ((ax[0], [(fields["front"], BLUE, "front less its mean $[d_i]$")]),
                             (ax[1], [(fields[key], colour, lab) for key, colour, lab in (("n_i", BLUE, "$n_i/n_0$"), ("B", ORANGE, "$|B|/B_0$"))]),
                             (ax[2], [(v, colour, lab) for (_, v), colour, lab in
                                      zip(ions, (BLUE, ORANGE, AQUA, INK), ("left the front upstream", "twice or more", "three times or more", f"above {ENERGETIC:g} $E_p$"))])):
            for (v, e, *_), colour, lab in curves:
                axis.errorbar(d, v, e, color=colour, ls=ls, lw=1.3, marker="o", ms=3, capsize=2, label=lab + name)
    ax[0].set_title("Front")
    ax[1].set_title(f"{BEHIND_DI[0]:g} to {BEHIND_DI[1]:g} $d_i$ behind the front")
    ax[2].set_title("Ions by where they first met the front [%]")
    if C["ions"] is not None:
        ax[2].set_yscale("symlog", linthresh=0.1)
        ax[2].set_ylim(0, 10 * max(ax[2].get_ylim()[1], 1))  # room for the legend
    for axis in ax:
        axis.axvline(0, color=INK2, lw=0.8)
        axis.set_xlabel(r"$y - y_{cross}$ $[d_i]$")
        if axis.lines and axis.get_legend_handles_labels()[0]:
            axis.legend(ncol=2)
    path = os.path.join(a.out, "crossing" + {"p = +1": "_plus", "p = −1": "_minus"}.get(label, "") + ".png")
    fig.savefig(path, dpi=120)
    plt.close(fig)
    print(f"wrote {path}")


# --------------------------------------------------------------------------- #


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("equilibrium", "shock", "tearing", "crossing"))
    p.add_argument("outdir", help="simulation output folder (holds fields/)")
    p.add_argument("--control", default=None, help="output folder of the run without the sheet (tearing: without the piston; for tilted sheets: shock and crossing only)")
    p.add_argument("--out", default=None, help="where to write (default: the folder above OUTDIR)")
    p.add_argument("--tavg", type=float, default=1.0, help="equilibrium: averaging time [1/Omega_ci]")
    p.add_argument("--tform", type=float, default=2.0, help="shock, crossing: formed after this time [1/Omega_ci]")
    p.add_argument("--tsettle", type=float, default=1.0,
                   help="shock: speed after the sheet from this long after the front left it [1/Omega_ci]")
    p.add_argument("--tlate", type=float, default=2.0,
                   help="shock: downstream averages from this long after the front left the sheet [1/Omega_ci]")
    p.add_argument("--times", type=float, nargs="+", default=None, help="tearing: times of the maps [1/Omega_ci]")
    p.add_argument("--half", type=float, default=5.0, help="tearing: half-width of the maps in x [d_i] (tilted sheets: how far they go ahead of the front)")
    p.add_argument("--nmax", type=float, default=6.0, help="tearing: density range of the maps [n0]")
    p.add_argument("--jmax", type=float, default=60.0, help="tearing: current range of the maps [1e-3 q0 n0 c]")
    p.add_argument("--dA", type=float, default=5.0, help="tearing: flux between the drawn field lines [B0 d_e]")
    p.add_argument("--bpls", default=None, help="path to the ADIOS2 bpls tool (fallback reader)")
    a = p.parse_args()
    a.out = a.out or os.path.dirname(os.path.abspath(a.outdir.rstrip("/")))
    os.makedirs(a.out, exist_ok=True)
    {"equilibrium": cmd_equilibrium, "shock": cmd_shock, "tearing": cmd_tearing, "crossing": cmd_crossing}[a.command](a)


if __name__ == "__main__":
    main()
