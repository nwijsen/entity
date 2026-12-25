#!/usr/bin/env python3
"""
Visualise `shock_piston` output (1D and 2D).

    python shock_piston.py OUTDIR COMMAND [options]

OUTDIR is the simulation output folder (the one holding fields/, particles/,
spectra/ and <name>.info), e.g. runs/test1d/shock_piston.

Commands
  info                                   parameters, derived scales, snapshots, variables
  snap     -q N_2 Bz Ey -t 500           fields at one time: 2D colour maps, 1D (or --yavg) lines
  profiles -q N_2 Bz -t 250 500 750      y-averaged profiles at several times, overlaid
  xt       -q N_2 Bz                     space-time (x-t) diagrams of y-averaged fields
  shock                                  shock position, speed, compression and Mach number vs t
  phase    -s 2 1 -p x ux -t 500         particle phase space (axes: x y ux uy uz E)
  spectra  -s 1 2 -t 250 500 --xrange 40 80   energy spectra, optionally in an x-window

Quantities (-q)
  N_1 N_2 N        density / upstream density (species 1, 2, total)
  Bx By Bz B       magnetic field / B0 (B = |B|)
  Ex Ey Ez         electric field [B0] (ion units: [v_A B0])
  Jx Jy Jz         current density [code units]
  Vx_s Vy_s Vz_s   bulk velocity of species s [c] (ion units: [v_A])
  T_s              temperature, trace/3 [m_e c^2] (ion units: / initial T_s)
  Txx_s Tyy_s Tzz_s, Tpar_s, Tperp_s, A_s = Tperp/Tpar   (same units)
  any raw variable from the files (e.g. fT12_2)

Common options
  -t ...           times (nearest snapshot): numbers, `first`, `last`, `all`
  --units ion      x in d_i, t in 1/Omega_ci, V in v_A (default: code: d_e, 1/omega_pe, c)
  --xrange A B     restrict x (in the chosen units and frame)
  --frame piston   measure x from the piston, x - x_piston(t) (default: lab
                   frame = upstream rest frame). Handy with a moving window.
  --save FILE      write the figure instead of showing it; with several times
                   (snap/phase), FILE gets a _NNNN suffix per frame
  --lim Q:MIN:MAX  colour/axis limits for a quantity (repeatable)

Moving window (setup.moving_window = true): every snapshot carries its own x
grid; x-t diagrams are drawn on a common grid with the area outside the box
left blank.

Reading: uses the `adios2` python module if available, otherwise the `bpls`
tool of an ADIOS2 build (found on PATH, via --bpls, $BPLS, or in build*/ of
this repository).
"""

import argparse
import glob
import math
import os
import re
import shutil
import subprocess
import sys
import warnings

import numpy as np

# all-NaN columns (e.g. temperatures in the empty region behind the piston)
warnings.filterwarnings("ignore", message="Mean of empty slice")

# --------------------------------------------------------------------------- #
#  Readers                                                                     #
# --------------------------------------------------------------------------- #


def _parse_value(s):
    """Parse an attribute value as printed by bpls / adios2 ('1', '"a"', '{1, 2}')."""
    s = s.strip()
    if s.startswith("{") and s.endswith("}"):
        inner = s[1:-1].strip()
        return [_parse_value(v) for v in inner.split(",")] if inner else []
    if s.startswith('"') and s.endswith('"'):
        return s[1:-1]
    try:
        return int(s)
    except ValueError:
        try:
            return float(s)
        except ValueError:
            return s


class AdiosBackend:
    name = "adios2"

    def __init__(self):
        import adios2  # noqa: F401

        self.adios2 = adios2

    def variables(self, path):
        with self.adios2.FileReader(path) as f:
            v = f.available_variables()
        out = {}
        for n, info in v.items():
            shp = info.get("Shape", "").strip()
            out[n] = tuple(int(s) for s in shp.split(",")) if shp else ()
        return out

    def attributes(self, path):
        with self.adios2.FileReader(path) as f:
            a = f.available_attributes()
        return {n: _parse_value(info.get("Value", "")) for n, info in a.items()}

    def read(self, path, names):
        out = {}
        with self.adios2.FileReader(path) as f:
            for n in names:
                arr = np.asarray(f.read(n))
                out[n] = arr
        return out


class BplsBackend:
    name = "bpls"
    # e.g. "  float  fN_1  {100, 1200}", "; double  Time  scalar" (dump with -y)
    _header = re.compile(r"^[;\s]*([A-Za-z_]\w*)\s+(\S+)\s+(scalar|(\[\d+\]\*)?\{([\d,\s]+)\})")

    def __init__(self, exe):
        self.exe = exe

    def _run(self, args):
        res = subprocess.run([self.exe] + args, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"bpls failed: {' '.join(args)}\n{res.stderr}")
        return res.stdout.splitlines()

    def variables(self, path):
        out = {}
        for line in self._run([path]):
            m = self._header.match(line)
            if m:
                out[m.group(2)] = () if m.group(3) == "scalar" else tuple(
                    int(s) for s in m.group(5).split(","))
        return out

    def attributes(self, path):
        out = {}
        for line in self._run(["-A", "-l", path]):
            parts = line.split(None, 2)
            if len(parts) == 3 and " attr " in line and "=" in parts[2]:
                out[parts[1]] = _parse_value(parts[2].split("=", 1)[1])
        return out

    def read(self, path, names):
        out, shapes, cur = {}, {}, None
        for line in self._run([path, "-y", "-n", "100000000", "-d"] + list(names)):
            m = self._header.match(line)
            if m and m.group(2) in names:
                cur = m.group(2)
                shapes[cur] = () if m.group(3) == "scalar" else tuple(
                    int(s) for s in m.group(5).split(","))
                out[cur] = []
            elif line.lstrip().startswith(";"):  # "; step 0:", "; block 0: [0:200]"
                continue
            elif cur is not None and line.strip():
                out[cur] += line.split()
        return {n: np.array(v, dtype=float).reshape(shapes[n]) for n, v in out.items()}


def find_bpls(user=None):
    cands = [user, os.environ.get("BPLS"), shutil.which("bpls")]
    repo = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    cands += sorted(glob.glob(os.path.join(repo, "build*", "_deps", "adios2-build", "bin", "bpls")))
    for c in cands:
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return c
    return None


class Run:
    """Lazy access to the fields / particles / spectra snapshots of one run."""

    def __init__(self, outdir, bpls=None, units="code", frame="lab"):
        self.outdir = outdir.rstrip("/")
        try:
            self.io = AdiosBackend()
        except ImportError:
            exe = find_bpls(bpls)
            if exe is None:
                sys.exit("Neither the adios2 python module nor `bpls` was found "
                         "(pip install adios2, or pass --bpls /path/to/bpls).")
            self.io = BplsBackend(exe)
        self.files = {k: sorted(glob.glob(f"{self.outdir}/{k}/{k}.*.bp"))
                      for k in ("fields", "particles", "spectra")}
        if not self.files["fields"]:
            sys.exit(f"No fields/*.bp found in {self.outdir}")
        self.attrs = self.io.attributes(self.files["fields"][0])
        self._times = {}
        self._cache = {}
        self._read_species()
        self._derive_scales()
        self.units = units
        self.frame = frame

    # --- parameters ------------------------------------------------------- #
    def a(self, key, default=None):
        v = self.attrs.get(key, default)
        return v[0] if isinstance(v, list) and len(v) == 1 else v

    def _read_species(self):
        """Species labels and masses (not in the BP attributes): from <name>.info."""
        self.species = {}
        info = glob.glob(f"{self.outdir}/*.info")
        if info:
            txt = re.sub(r"\x1b\[[0-9;]*m", "", open(info[0]).read())
            for m in re.finditer(r"Species #(\d+):\s*\n\s*- Label: (\S+)\s*\n\s*- Mass: (\S+)", txt):
                self.species[int(m.group(1))] = (m.group(2), float(m.group(3)))
        if not self.species:
            print("warning: no <name>.info found, assuming e- (1) and i+ (2) with m_i/m_e = 25")
            self.species = {1: ("e-", 1.0), 2: ("i+", 25.0)}

    def _derive_scales(self):
        self.dim = int(self.a("grid.dim", 1))
        self.skindepth0 = float(self.a("scales.skindepth0"))
        self.larmor0 = float(self.a("scales.larmor0"))
        self.bmag = float(self.a("setup.Bmag", 1.0))
        self.vp = float(self.a("setup.piston_velocity", 0.0))
        self.t_start = float(self.a("setup.piston_start", 0.0))
        self.temp = float(self.a("setup.temperature", 0.0))
        self.temp_ratio = float(self.a("setup.temperature_ratio", 1.0))
        ext = np.ravel(np.asarray(self.attrs.get("grid.extent", [0.0, 1.0]), dtype=float))
        self.x0, self.x1_0 = float(ext[0]), float(ext[1])  # initial box in x
        self.window = bool(int(float(self.a("setup.moving_window", 0) or 0)))
        self.downstream_length = self.cut_margin = 0.0  # 0: the run does not cut its downstream
        if self.window:  # look at the last output: a restart can have added the cuts
            last = self.io.attributes(self.files["fields"][-1])
            self.downstream_length, self.cut_margin = (
                float(np.ravel(last.get(f"setup.{k}", 0.0))[0]) for k in ("downstream_length", "cut_margin"))
        masses = [m for _, m in self.species.values()]
        self.mime = max(masses) / min(masses)
        self.de = math.sqrt(2.0) * self.skindepth0  # n_e = n0 / 2 (ppc0 counts both species)
        self.di = self.de * math.sqrt(self.mime)
        self.wce_wpe = self.de * self.bmag / self.larmor0
        self.wci = self.bmag / (self.larmor0 * self.mime)
        self.vA = self.wce_wpe / math.sqrt(self.mime)
        self.n_s0 = 0.5  # upstream density of each species [n0]

    def T0(self, s):
        return self.temp if self.species[s][1] == min(m for _, m in self.species.values()) \
            else self.temp * self.temp_ratio

    # --- unit conversion -------------------------------------------------- #
    @property
    def ion(self):
        return self.units == "ion"

    def X(self, x):
        return x / self.di if self.ion else x

    def Tm(self, t):
        return t * self.wci if self.ion else t

    def xd(self, x, t):
        """Display x of a position at time t: chosen units and frame."""
        x = np.asarray(x, dtype=float)
        if self.frame == "piston":
            x = x - self.piston_x(t)
        return self.X(x)

    @property
    def xlabel(self):
        var = r"x - x_p" if self.frame == "piston" else "x"
        return rf"${var}\ [d_i]$" if self.ion else rf"${var}\ [d_e]$"

    @property
    def ylabel(self):
        return r"$y\ [d_i]$" if self.ion else r"$y\ [d_e]$"

    @property
    def tunit(self):
        return r"$\Omega_{ci}^{-1}$" if self.ion else r"$\omega_{pe}^{-1}$"

    @property
    def tlabel(self):
        return r"$t\ [\Omega_{ci}^{-1}]$" if self.ion else r"$t\ [\omega_{pe}^{-1}]$"

    def piston_x(self, t):
        """Position of the piston (after a cut of the downstream: of the wall)."""
        x = self.x0 + self.vp * max(t - self.t_start, 0.0)
        if not self.window:
            return min(x, self.x1_0)
        return x + self.cut_x(t)

    def cut_x(self, t):
        """How far cuts have moved the wall ahead of the piston's own path, by the last field
        output up to time t. As in pgen.hpp (CutCells): where the box is, minus where the
        window alone would have put it."""
        if not self.cut_margin:
            return 0.0
        i = max(int(np.searchsorted(self.times(), t + 1e-3)) - 1, 0)
        dx = (self.x1_0 - self.x0) / int(np.ravel(self.attrs["grid.resolution"])[0])
        order = int(self.a("algorithms.deposit.order", 1))
        ghosts = 2 if order <= 1 else (order + 1) // 2 + 1
        lag = int(self.a("setup.window_lag", ghosts + 1 + int(self.a("algorithms.current_filters"))))
        travel = self.vp * max(self.times()[i] - self.t_start, 0.0)
        window = max(math.floor(travel / dx) - lag, 0) // ghosts * ghosts
        step = ghosts * math.floor(np.float32(self.cut_margin) / (np.float32(ghosts) * np.float32(dx)) + 0.5)
        cells = round((self.grid(i)[0][0] - self.x0) / dx - 0.5) - window
        return step * round(cells / step) * dx  # whole cuts: `window` can be one shift off by round-off

    # --- snapshots -------------------------------------------------------- #
    def times(self, kind="fields"):
        if kind not in self._times:
            self._times[kind] = np.array(
                [float(np.ravel(self.io.read(f, ["Time"])["Time"])[0]) for f in self.files[kind]])
        return self._times[kind]

    def select(self, spec, kind="fields"):
        """Snapshot indices for -t arguments (times in display units)."""
        t = self.times(kind)
        if len(t) == 0:
            sys.exit(f"No {kind} output in {self.outdir}")
        spec = spec or ["last"]
        if spec == ["all"]:
            return list(range(len(t)))
        idx = []
        for s in spec:
            if s == "last":
                idx.append(len(t) - 1)
            elif s == "first":
                idx.append(0)
            else:
                idx.append(int(np.argmin(np.abs(self.Tm(t) - float(s)))))
        return idx

    def raw(self, kind, i, names):
        key = (kind, i)
        have = self._cache.setdefault(key, {})
        need = [n for n in names if n not in have]
        if need:
            data = self.io.read(self.files[kind][i], need)
            for n in need:
                if n not in data:
                    sys.exit(f"variable {n} not in {self.files[kind][i]}")
                arr = np.asarray(data[n], dtype=float)
                have[n] = arr
        return [have[n] for n in names]

    def variables(self, kind="fields"):
        return self.io.variables(self.files[kind][0])

    # --- fields ----------------------------------------------------------- #
    def grid(self, i=0):
        x = self.raw("fields", i, ["X1"])[0]
        y = self.raw("fields", i, ["X2"])[0] if self.dim >= 2 else np.array([0.0])
        return x, y

    def _as2d(self, arr, i):
        """Return a field as (ny, nx)."""
        x, y = self.grid(i)
        arr = np.squeeze(arr)
        if arr.ndim == 1:
            return arr[None, :]
        if arr.shape == (len(y), len(x)):
            return arr
        if arr.shape == (len(x), len(y)):
            return arr.T
        sys.exit(f"unexpected field shape {arr.shape} for grid {len(x)}x{len(y)}")

    def f(self, i, var):
        return self._as2d(self.raw("fields", i, [var])[0], i)

    def field(self, i, q):
        """Derived quantity q at snapshot i -> (array (ny, nx), label, signed)."""
        comp = {"x": 1, "y": 2, "z": 3}
        sp = lambda s: self.species.get(int(s), (f"s{s}", 1.0))  # noqa: E731
        m = re.fullmatch(r"N_(\d)", q)
        if m:
            s = m.group(1)
            return self.f(i, f"fN_{s}") / self.n_s0, rf"$n_{{{sp(s)[0]}}}/n_0$", False
        if q == "N":
            return (self.f(i, "fN_1") + self.f(i, "fN_2")) / (2 * self.n_s0), r"$n/n_0$", False
        m = re.fullmatch(r"([BEJ])([xyz])", q)
        if m:
            F, c = m.groups()
            arr = self.f(i, f"f{F}{comp[c]}")
            if F == "B":
                return arr / self.bmag, rf"$B_{c}/B_0$", c != "z"
            if F == "E":
                if self.ion:
                    return arr / (self.vA * self.bmag), rf"$E_{c}/v_A B_0$", True
                return arr, rf"$E_{c}\ [B_0]$", True
            return arr, rf"$J_{c}$ [code]", True
        if q == "B":
            b = [self.f(i, f"fB{k}") for k in (1, 2, 3)]
            return np.sqrt(sum(bb**2 for bb in b)) / self.bmag, r"$|B|/B_0$", False
        m = re.fullmatch(r"V([xyz])_(\d)", q)
        if m:
            c, s = m.groups()
            arr = self.f(i, f"fV{comp[c]}_{s}")
            if self.ion:
                return arr / self.vA, rf"$V_{{{c},{sp(s)[0]}}}/v_A$", True
            return arr, rf"$V_{{{c},{sp(s)[0]}}}\ [c]$", True
        m = re.fullmatch(r"(T|Txx|Tyy|Tzz|Tpar|Tperp|A)_(\d)", q)
        if m:
            kind, s = m.groups()
            return self._temperature(i, kind, int(s))
        if q in self.variables("fields"):
            return self.f(i, q), q, True
        sys.exit(f"unknown quantity {q!r} (see `--help`)")

    def _temperature(self, i, kind, s):
        lab, mass = self.species[s]
        n = self.f(i, f"fN_{s}")
        V = [self.f(i, f"fV{k}_{s}") for k in (1, 2, 3)]
        P = {}
        # pressure tensor P_ab = T^ab - m n V_a V_b   (T^ab = n m <u^a u^b / gamma>)
        for a in (1, 2, 3):
            for b in range(a, 4):
                P[(a, b)] = self.f(i, f"fT{a}{b}_{s}") - mass * n * V[a - 1] * V[b - 1]
                P[(b, a)] = P[(a, b)]
        with np.errstate(divide="ignore", invalid="ignore"):
            good = n > 0.05 * self.n_s0
            ninv = np.where(good, 1.0 / np.where(good, n, 1.0), np.nan)
            if kind in ("Txx", "Tyy", "Tzz"):
                k = {"Txx": 1, "Tyy": 2, "Tzz": 3}[kind]
                T, name = P[(k, k)] * ninv, rf"T_{{{kind[1:]},{lab}}}"
            elif kind == "T":
                T, name = (P[(1, 1)] + P[(2, 2)] + P[(3, 3)]) * ninv / 3.0, rf"T_{{{lab}}}"
            else:
                Bv = [self.f(i, f"fB{k}") for k in (1, 2, 3)]
                Bn = np.sqrt(sum(b**2 for b in Bv))
                bh = [b / np.where(Bn > 0, Bn, 1.0) for b in Bv]
                Tpar = sum(bh[a] * P[(a + 1, b + 1)] * bh[b] for a in range(3) for b in range(3)) * ninv
                trace = (P[(1, 1)] + P[(2, 2)] + P[(3, 3)]) * ninv
                Tperp = 0.5 * (trace - Tpar)
                if kind == "A":
                    return Tperp / Tpar, rf"$T_{{\perp}}/T_{{\parallel}}\ ({lab})$", False
                T, name = (Tpar, rf"T_{{\parallel,{lab}}}") if kind == "Tpar" else \
                    (Tperp, rf"T_{{\perp,{lab}}}")
        if self.ion:
            return T / self.T0(s), rf"${name}/T_{{0}}$", False
        return T, rf"${name}\ [m_e c^2]$", False


# --------------------------------------------------------------------------- #
#  Helpers                                                                     #
# --------------------------------------------------------------------------- #


def smooth(a, n):
    """Running mean over n points (nan-aware, same length)."""
    if n <= 1:
        return a
    good = np.isfinite(a)
    k = np.ones(int(n))
    num = np.convolve(np.where(good, a, 0.0), k, mode="same")
    den = np.convolve(good.astype(float), k, mode="same")
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den


def smooth2d(a, n):
    """Box filter of n x n cells (nan-aware) for 2D maps."""
    if n <= 1:
        return a
    a = np.apply_along_axis(smooth, 1, a, n)
    return np.apply_along_axis(smooth, 0, a, n) if a.shape[0] > 1 else a


def parse_lims(items):
    lims = {}
    for it in items or []:
        q, lo, hi = it.rsplit(":", 2)
        lims[q] = (float(lo), float(hi))
    return lims


def auto_lim(arr, signed, lim=None):
    if lim:
        return lim
    a = arr[np.isfinite(arr)]
    if a.size == 0:
        return (0, 1)
    if signed:
        v = np.percentile(np.abs(a), 99.5)
        return (-v, v) if v > 0 else (-1, 1)
    lo, hi = np.percentile(a, [0.5, 99.5])
    return (min(lo, 0.0) if lo > -0.1 * hi else lo, hi if hi > lo else lo + 1)


def xmask(X, xrange):
    """Mask for display coordinates X within --xrange."""
    if not xrange:
        return np.ones_like(X, dtype=bool)
    return (X >= xrange[0]) & (X <= xrange[1])


def finish(fig, args, suffix=None):
    import matplotlib.pyplot as plt

    if args.save:
        root, ext = os.path.splitext(args.save)
        fname = f"{root}_{suffix}{ext or '.png'}" if suffix is not None else (args.save if ext else args.save + ".png")
        fig.savefig(fname, dpi=args.dpi, bbox_inches="tight")
        print(f"saved {fname}")
        plt.close(fig)
    else:
        plt.show()


# --------------------------------------------------------------------------- #
#  Commands                                                                    #
# --------------------------------------------------------------------------- #


def cmd_info(run, args):
    t = run.times("fields")
    print(f"output       : {run.outdir}   (reader: {run.io.name})")
    print(f"dimension    : {run.dim}D, grid {run.a('grid.resolution')}, extent {run.attrs.get('grid.extent')}")
    print(f"boundaries   : fields {run.attrs.get('grid.boundaries.fields')}, "
          f"particles {run.attrs.get('grid.boundaries.particles')}")
    if run.window:
        xa, _ = run.grid(0)
        xb, _ = run.grid(len(t) - 1)
        print(f"moving window: on (follows the piston); box x = {xa[0]:.4g}...{xa[-1]:.4g} "
              f"at t = {t[0]:.4g}, {xb[0]:.4g}...{xb[-1]:.4g} at t = {t[-1]:.4g}")
    print(f"species      : " + ", ".join(f"#{k} {l} (m={m:g})" for k, (l, m) in run.species.items()))
    print(f"dt           : {run.a('algorithms.timestep.dt'):.4g} / omega_pe, runtime "
          f"{run.a('simulation.runtime'):g}")
    print("--- physics ---")
    print(f"m_i/m_e      = {run.mime:g}")
    print(f"omega_pe/Omega_ce = {1 / run.wce_wpe:.4g}")
    print(f"d_e = {run.de:.4g}, d_i = {run.di:.4g}  [code length]")
    print(f"1/Omega_ci   = {1 / run.wci:.4g}  [code time]")
    print(f"v_A,i / c    = {run.vA:.4g}")
    print(f"v_piston / c = {run.vp:.4g}   ->  M_A (piston frame) = {run.vp / run.vA:.3g}")
    beta_e = 2 * run.temp / run.wce_wpe**2
    print(f"beta_e = {beta_e:.3g}, beta_i = {beta_e * run.temp_ratio:.3g}  "
          f"(kT_e = {run.temp:g} m_e c^2, T_i/T_e = {run.temp_ratio:g})")
    print(f"theta_Bn     = {run.a('setup.Btheta', 0):g} deg, phi = {run.a('setup.Bphi', 0):g} deg")
    print("--- output ---")
    for k in ("fields", "particles", "spectra"):
        tk = run.times(k) if run.files[k] else []
        if len(tk):
            print(f"{k:10s}: {len(tk)} snapshots, t = {tk[0]:.4g} ... {tk[-1]:.4g} "
                  f"({run.Tm(tk[0]):.3g} ... {run.Tm(tk[-1]):.3g} {'/Omega_ci' if run.ion else '/omega_pe'})")
        else:
            print(f"{k:10s}: none")
    print("field variables:", " ".join(sorted(v for v in run.variables("fields") if v.startswith("f"))))
    if run.files["particles"]:
        print("particle variables:", " ".join(sorted(run.variables("particles"))))


def cmd_snap(run, args):
    import matplotlib.pyplot as plt

    lims = parse_lims(args.lim)
    idx = run.select(args.t)
    for frame, i in enumerate(idx):
        t = run.times()[i]
        x, y = run.grid(i)
        mk = xmask(run.xd(x, t), args.xrange)
        X, Y = run.xd(x[mk], t), run.X(y)
        two_d = run.dim >= 2 and not args.yavg
        nq = len(args.q)
        if two_d:
            aspect = (Y[-1] - Y[0]) / max(X[-1] - X[0], 1e-30)
            h = min(max(10 * aspect, 0.9), 4.0)
            fig, axs = plt.subplots(nq, 1, figsize=(10, h * nq + 0.6), sharex=True, squeeze=False)
        else:
            fig, axs = plt.subplots(nq, 1, figsize=(10, 1.7 * nq + 0.6), sharex=True, squeeze=False)
        axs = axs[:, 0]
        for ax, q in zip(axs, args.q):
            arr, label, signed = run.field(i, q)
            arr = arr[:, mk]
            if two_d:
                arr = smooth2d(arr, args.smooth)
                lo, hi = auto_lim(arr, signed, lims.get(q))
                dx, dy = (X[1] - X[0]) / 2, ((Y[1] - Y[0]) / 2 if len(Y) > 1 else 0.5)
                im = ax.imshow(arr, origin="lower", aspect="auto",
                               extent=[X[0] - dx, X[-1] + dx, Y[0] - dy, Y[-1] + dy],
                               cmap="RdBu_r" if signed else "inferno", vmin=lo, vmax=hi,
                               interpolation="nearest")
                fig.colorbar(im, ax=ax, pad=0.01, fraction=0.03).set_label(label)
                ax.set_ylabel(run.ylabel)
            else:
                prof = smooth(np.nanmean(arr, axis=0), args.smooth)
                ax.plot(X, prof, lw=0.8, color="k")
                if q in lims:
                    ax.set_ylim(*lims[q])
                if signed:
                    ax.axhline(0, color="0.6", lw=0.5)
                ax.set_ylabel(label)
            if not args.no_piston and run.vp > 0:
                ax.axvline(run.xd(run.piston_x(t), t), color="c", ls="--", lw=0.8)
        axs[-1].set_xlabel(run.xlabel)
        axs[0].set_title(f"t = {run.Tm(t):.4g} {run.tunit}")
        fig.tight_layout()
        finish(fig, args, suffix=f"{frame:04d}" if len(idx) > 1 else None)


def cmd_profiles(run, args):
    import matplotlib.pyplot as plt

    lims = parse_lims(args.lim)
    tt = run.times()
    idx = run.select(args.t) if args.t else list(
        np.unique(np.linspace(0, len(tt) - 1, min(6, len(tt))).astype(int)))
    fig, axs = plt.subplots(len(args.q), 1, figsize=(10, 2.2 * len(args.q) + 0.6),
                            sharex=True, squeeze=False)
    cmap = plt.get_cmap("viridis")
    for ax, q in zip(axs[:, 0], args.q):
        for k, i in enumerate(idx):
            x, _ = run.grid(i)  # own grid per snapshot (moving window)
            X = run.xd(x, tt[i])
            mk = xmask(X, args.xrange)
            arr, label, signed = run.field(i, q)
            prof = smooth(np.nanmean(arr[:, mk], axis=0), args.smooth)
            ax.plot(X[mk], prof, lw=0.8, color=cmap(k / max(len(idx) - 1, 1)),
                    label=f"{run.Tm(tt[i]):.3g}")
        ax.set_ylabel(label)
        if q in lims:
            ax.set_ylim(*lims[q])
    axs[0, 0].legend(title=run.tlabel, fontsize=7, ncol=min(len(idx), 6), loc="upper right")
    axs[-1, 0].set_xlabel(run.xlabel)
    fig.tight_layout()
    finish(fig, args)


def cmd_xt(run, args):
    import matplotlib.pyplot as plt

    lims = parse_lims(args.lim)
    tt = run.times()
    T = run.Tm(tt)
    # common display grid covering every snapshot (the box moves with a
    # moving window, or in the piston frame); outside a snapshot's box: NaN
    Xs = [run.xd(run.grid(i)[0], t) for i, t in enumerate(tt)]
    dX = abs(Xs[0][1] - Xs[0][0])
    lo_x = min(Xi.min() for Xi in Xs)
    hi_x = max(Xi.max() for Xi in Xs)
    X = lo_x + dX * np.arange(int(round((hi_x - lo_x) / dX)) + 1)
    mk = xmask(X, args.xrange)
    X = X[mk]
    fig, axs = plt.subplots(1, len(args.q), figsize=(4.2 * len(args.q) + 1, 5),
                            sharey=True, squeeze=False)
    track = shock_track(run, args) if args.track else None
    for ax, q in zip(axs[0], args.q):
        rows = []
        for i in range(len(tt)):
            arr, label, signed = run.field(i, q)
            prof = smooth(np.nanmean(arr, axis=0), args.smooth)
            rows.append(np.interp(X, Xs[i], prof, left=np.nan, right=np.nan))
        st = np.array(rows)
        lo, hi = auto_lim(st, signed, lims.get(q))
        dt = (T[1] - T[0]) / 2 if len(T) > 1 else 0.5
        im = ax.imshow(st, origin="lower", aspect="auto", interpolation="nearest",
                       extent=[X[0], X[-1], T[0] - dt, T[-1] + dt],
                       cmap="RdBu_r" if signed else "inferno", vmin=lo, vmax=hi)
        fig.colorbar(im, ax=ax, pad=0.01).set_label(label)
        if not args.no_piston and run.vp > 0:
            ax.plot([run.xd(run.piston_x(t), t) for t in tt], T, "c--", lw=0.8)
        if track is not None:
            ok = np.isfinite(track["xs"])
            ax.plot([run.xd(xs, t) for xs, t in zip(track["xs"][ok], tt[ok])], T[ok], "w.", ms=3)
        ax.set_xlim(X[0], X[-1])
        ax.set_xlabel(run.xlabel)
    axs[0, 0].set_ylabel(run.tlabel)
    fig.tight_layout()
    finish(fig, args)


def shock_track(run, args):
    """Shock position from the y-averaged ion density (rightmost x where n > thr)."""
    tt = run.times()
    x, _ = run.grid(0)
    dxc = x[1] - x[0]
    s_ion = max(run.species, key=lambda k: run.species[k][1])
    nsm = max(1, int(round(args.smooth_de * run.de / dxc)))
    margin = args.margin_de * run.de
    res = {k: np.full(len(tt), np.nan) for k in ("xs", "r_n", "r_B", "vx_d", "ripple")}
    for i, t in enumerate(tt):
        x, _ = run.grid(i)  # own grid per snapshot (moving window)
        n2 = run.f(i, f"fN_{s_ion}") / run.n_s0
        prof = smooth(n2.mean(axis=0), nsm)
        above = np.where(prof > args.threshold)[0]
        if not len(above):
            continue
        xs = x[above[-1]]
        res["xs"][i] = xs
        if n2.shape[0] > 1:
            rows = [np.where(smooth(r, nsm) > args.threshold)[0] for r in n2]
            pos = [x[r[-1]] for r in rows if len(r)]
            res["ripple"][i] = np.std(pos) if pos else np.nan
        xp = run.piston_x(t)
        sel = (x > xp + margin) & (x < xs - margin)
        if sel.sum() > 5:
            Bt = np.sqrt(run.f(i, "fB2") ** 2 + run.f(i, "fB3") ** 2).mean(axis=0)
            Bt0 = run.bmag * math.sin(math.radians(float(run.a("setup.Btheta", 90))))
            res["r_n"][i] = n2.mean(axis=0)[sel].mean()
            res["r_B"][i] = Bt[sel].mean() / Bt0 if Bt0 > 1e-6 else np.nan
            res["vx_d"][i] = run.f(i, f"fV1_{s_ion}").mean(axis=0)[sel].mean()
    return res


def cmd_shock(run, args):
    import matplotlib.pyplot as plt

    tt = run.times()
    tr = shock_track(run, args)
    xs = tr["xs"]
    ok = np.isfinite(xs) & np.isfinite(tr["r_n"])
    if args.tfit is not None:
        ok &= run.Tm(tt) >= args.tfit
    else:
        ok_idx = np.where(ok)[0]
        ok[ok_idx[: len(ok_idx) // 2]] = False  # fit the second half of the detected track
    print(f"{'t':>8} {'x_piston':>9} {'x_shock':>9} {'n_d/n_u':>8} {'Bt_d/Bt0':>9} "
          f"{'Vx_i,d':>8} {'ripple':>8}   [{'d_i, 1/Omega_ci' if run.ion else 'd_e, 1/omega_pe'}; V in c]")
    for i, t in enumerate(tt):
        print(f"{run.Tm(t):8.3g} {run.X(run.piston_x(t)):9.4g} {run.X(xs[i]):9.4g} "
              f"{tr['r_n'][i]:8.3f} {tr['r_B'][i]:9.3f} {tr['vx_d'][i]:8.4f} {run.X(tr['ripple'][i]):8.3g}")
    fit = None
    if ok.sum() >= 2:
        fit = np.polyfit(tt[ok], xs[ok], 1)
        vs = fit[0]
        print(f"\nshock speed (fit over {ok.sum()} snapshots) = {vs:.4g} c = {vs / run.vp:.3f} v_piston")
        print(f"  compression from kinematics v_s/(v_s - v_p) = {vs / (vs - run.vp):.3f}")
        print(f"  measured n_d/n_u (same snapshots)           = {np.nanmean(tr['r_n'][ok]):.3f}")
        print(f"  Alfven Mach number, shock frame (v_s/v_A)   = {vs / run.vA:.3f}")
        print(f"  Alfven Mach number, downstream frame        = {(vs - run.vp) / run.vA:.3f}")
    else:
        print("\nshock not detected in enough snapshots to fit a speed "
              "(lower --threshold or wait for the shock to form)")
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    T = run.Tm(tt)
    axs[0].plot(T, run.X(xs), "k.", label="shock")
    axs[0].plot(T, [run.X(run.piston_x(t)) for t in tt], "c--", label="piston")
    if fit is not None:
        axs[0].plot(T[ok], run.X(np.polyval(fit, tt[ok])), "r-", lw=1,
                    label=f"fit: $v_s$ = {fit[0] / run.vp:.2f} $v_p$")
    axs[0].set_xlabel(run.tlabel)
    axs[0].set_ylabel(run.xlabel)
    axs[0].legend(fontsize=8)
    axs[1].plot(T, tr["r_n"], "k.-", lw=0.6, label=r"$n_d/n_u$")
    axs[1].plot(T, tr["r_B"], "b.-", lw=0.6, label=r"$B_{t,d}/B_{t,0}$")
    axs[1].set_xlabel(run.tlabel)
    axs[1].set_ylabel("compression")
    axs[1].legend(fontsize=8)
    fig.tight_layout()
    finish(fig, args)


def particle_axis(run, s, i, name):
    lab, mass = run.species[s]
    t = run.times("particles")[i]
    u = {k: run.raw("particles", i, [f"pU{n}_{s}"])[0] for k, n in (("ux", 1), ("uy", 2), ("uz", 3))}
    if name == "x":
        return run.xd(run.raw("particles", i, [f"pX1_{s}"])[0], t), run.xlabel
    if name == "y":
        return run.X(run.raw("particles", i, [f"pX2_{s}"])[0]), run.ylabel
    if name in u:
        if run.ion:
            return u[name] / run.vA, rf"${name[0]}_{name[1]}/v_A$ ({lab})"
        return u[name], rf"${name[0]}_{name[1]}\ [c]$ ({lab})"
    if name == "E":
        g = np.sqrt(1 + u["ux"] ** 2 + u["uy"] ** 2 + u["uz"] ** 2)
        return np.log10(np.maximum(g - 1, 1e-12)), rf"$\log_{{10}}(\gamma-1)$ ({lab})"
    sys.exit(f"unknown particle axis {name!r} (x y ux uy uz E)")


def cmd_phase(run, args):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    if len(args.p) != 2:
        sys.exit("-p takes two axes, e.g. -p x ux")
    idx = run.select(args.t, "particles")
    tt = run.times("particles")
    for frame, i in enumerate(idx):
        fig, axs = plt.subplots(len(args.s), 1, figsize=(10, 2.6 * len(args.s) + 0.6),
                                sharex=args.p[0] in ("x", "y"), squeeze=False)
        for ax, s in zip(axs[:, 0], args.s):
            a, la = particle_axis(run, s, i, args.p[0])
            b, lb = particle_axis(run, s, i, args.p[1])
            w = run.raw("particles", i, [f"pW_{s}"])[0]
            sel = np.isfinite(a) & np.isfinite(b)
            if args.xrange and args.p[0] == "x":
                sel &= (a >= args.xrange[0]) & (a <= args.xrange[1])
            if sel.sum() == 0:
                ax.text(0.5, 0.5, "no particles", transform=ax.transAxes, ha="center")
                continue
            if sel.sum() < args.scatter_below:  # sparse output: plain scatter
                ax.scatter(a[sel], b[sel], s=1.5, c="k", lw=0, alpha=0.6, rasterized=True)
            else:
                h, ea, eb = np.histogram2d(a[sel], b[sel], bins=args.bins, weights=w[sel])
                h = np.ma.masked_less_equal(h, 0)
                im = ax.pcolormesh(ea, eb, h.T, norm=LogNorm(), cmap="viridis", shading="flat")
                fig.colorbar(im, ax=ax, pad=0.01).set_label("counts")
            if args.p[0] == "x" and not args.no_piston and run.vp > 0:
                ax.axvline(run.xd(run.piston_x(tt[i]), tt[i]), color="c", ls="--", lw=0.8)
            ax.set_xlabel(la)
            ax.set_ylabel(lb)
        axs[0, 0].set_title(f"t = {run.Tm(tt[i]):.4g} {run.tunit}   (particle output, every "
                            f"{run.a('output.particles.stride')}th particle)")
        fig.tight_layout()
        finish(fig, args, suffix=f"{frame:04d}" if len(idx) > 1 else None)


def cmd_spectra(run, args):
    import matplotlib.pyplot as plt

    tt = run.times("spectra")
    idx = run.select(args.t, "spectra") if args.t else list(
        np.unique(np.linspace(0, len(tt) - 1, min(6, len(tt))).astype(int)))
    fig, axs = plt.subplots(1, len(args.s), figsize=(5.2 * len(args.s), 4.2), squeeze=False)
    cmap = plt.get_cmap("viridis")
    for ax, s in zip(axs[0], args.s):
        for k, i in enumerate(idx):
            e, dn = run.raw("spectra", i, ["sEbn", f"sN_{s}"])
            e = np.ravel(e)
            dn = np.squeeze(dn)
            if dn.ndim == 2:  # (spatial bin, energy bin)
                xb = np.ravel(run.raw("spectra", i, ["sX1bn"])[0])
                xc = run.xd(0.5 * (xb[1:] + xb[:-1]), tt[i])
                sel = np.ones_like(xc, dtype=bool)
                if args.xrange:
                    sel = (xc >= args.xrange[0]) & (xc <= args.xrange[1])
                dn = dn[sel].sum(axis=0)
            ec = np.sqrt(e[1:] * e[:-1])
            y = dn / np.log(e[1:] / e[:-1])  # dN / dln(E) = E dN/dE
            if args.norm:
                y = y / max(y.sum(), 1e-30)
            ax.loglog(ec, np.where(y > 0, y, np.nan), color=cmap(k / max(len(idx) - 1, 1)),
                      lw=0.9, label=f"{run.Tm(tt[i]):.3g}")
        lab, _ = run.species[s]
        ax.set_xlabel(rf"$\gamma - 1$ [$m_{{{lab}}} c^2$]")
        ax.set_ylabel(r"$E\,dN/dE$" + (" (normalised)" if args.norm else ""))
        win = f", {args.xrange[0]:g} < x < {args.xrange[1]:g}" if args.xrange else ""
        ax.set_title(f"{lab}{win}")
    axs[0, 0].legend(title=run.tlabel, fontsize=7)
    fig.tight_layout()
    finish(fig, args)


# --------------------------------------------------------------------------- #


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("outdir", help="simulation output folder (holds fields/, particles/, ...)")
    p.add_argument("command", choices=["info", "snap", "profiles", "xt", "shock", "phase", "spectra"])
    p.add_argument("-q", nargs="+", default=None, help="quantities (see list above)")
    p.add_argument("-t", nargs="+", default=None, help="times: numbers, first, last, all")
    p.add_argument("-s", nargs="+", type=int, default=None, help="species indices (phase, spectra)")
    p.add_argument("-p", nargs=2, default=["x", "ux"], help="phase-space axes (x y ux uy uz E)")
    p.add_argument("--units", choices=["code", "ion"], default="code")
    p.add_argument("--frame", choices=["lab", "piston"], default="lab",
                   help="x measured in the lab (upstream rest) frame or from the piston")
    p.add_argument("--xrange", nargs=2, type=float, default=None)
    p.add_argument("--yavg", action="store_true", help="snap: show y-averaged lines in 2D")
    p.add_argument("--smooth", type=int, default=1,
                   help="running mean over N cells (lines) or N x N box filter (2D maps)")
    p.add_argument("--lim", action="append", help="Q:MIN:MAX limits (repeatable)")
    p.add_argument("--bins", nargs=2, type=int, default=[400, 200], help="phase-space bins")
    p.add_argument("--scatter-below", type=int, default=20000,
                   help="phase: scatter plot instead of histogram below this many particles")
    p.add_argument("--norm", action="store_true", help="spectra: normalise each curve")
    p.add_argument("--track", action="store_true", help="xt: overlay the detected shock position")
    p.add_argument("--threshold", type=float, default=2.0,
                   help="shock: n_i/n_0 threshold defining the shock front (default 2)")
    p.add_argument("--smooth-de", type=float, default=5.0, help="shock: smoothing length [d_e]")
    p.add_argument("--margin-de", type=float, default=10.0,
                   help="shock: downstream average excludes this distance [d_e] from piston and shock")
    p.add_argument("--tfit", type=float, default=None, help="shock: fit speed for t >= TFIT (display units)")
    p.add_argument("--no-piston", action="store_true", help="do not mark the piston position")
    p.add_argument("--save", default=None, help="save figure to this file instead of showing it")
    p.add_argument("--dpi", type=int, default=150)
    p.add_argument("--bpls", default=None, help="path to the ADIOS2 bpls tool (fallback reader)")
    args = p.parse_args()

    if args.command != "info":
        import matplotlib

        if args.save or (sys.platform.startswith("linux") and not os.environ.get("DISPLAY")):
            matplotlib.use("Agg")
            if not args.save:
                args.save = f"{args.command}.png"
    run = Run(args.outdir, bpls=args.bpls, units=args.units, frame=args.frame)
    if args.q is None:
        args.q = {"snap": ["N_1", "N_2", "Bz", "Ex", "Ey", "Vx_2", "T_2"],
                  "profiles": ["N_2", "Bz", "T_2"],
                  "xt": ["N_2", "Bz"]}.get(args.command, ["N_2"])
    if args.s is None:
        args.s = sorted(run.species, reverse=True) if args.command == "phase" else sorted(run.species)
    {"info": cmd_info, "snap": cmd_snap, "profiles": cmd_profiles, "xt": cmd_xt,
     "shock": cmd_shock, "phase": cmd_phase, "spectra": cmd_spectra}[args.command](run, args)


if __name__ == "__main__":
    main()
