#!/usr/bin/env python3
"""
Ion acceleration in shock_piston and shock_csheet runs (1D and 2D).

    python acceleration.py RUN [RUN ...] [--out DIR] [--formed T] [--jobs N]

A RUN is the output folder of a run (with fields/, particles/ and <name>.info).
Prints tables and writes them as <name>_acceleration.md, with the figures
<name>_spectra.png and <name>_tracks.png, to DIR (default: the folder that holds
RUN). Several runs are compared in acceleration_runs.md.

- Energetic ions against time: the maximum energy, and the number and energy of
  the ions above 5, 10 and 20 E_p (E_p: an ion at the piston speed). Spectra within
  10 d_i ahead of the front (upstream) and behind it (downstream). All in the
  upstream frame, in which the upstream plasma is at rest, and in the shock frame,
  which moves with the mean speed of the front.
- Ions followed by number: energy and distance to the front against time, how often
  they cross the front, their energy every time they leave it upstream, and where
  they gain it: for all ions together, and one by one for the most energetic ones.

The ions are kept apart in three groups:
- shock: never touched by the piston or a wall;
- piston: reflected by the piston before the shock had formed (--formed; default:
  when the front is 2 v_p / Omega_ci ahead of the piston, the gyroradius of these ions
  upstream). Many run ahead of the shock, with energy that the piston gave them;
- wall: sent back later, by the piston, by the wall that takes its place when the
  downstream is cut, or by x_max.

Definitions:
- Front: the last place where n_i, averaged over 5 d_e, is above twice the upstream
  density (with current sheets: twice the density loaded there). In 2D every row of
  cells along x has its own.
- An ion has crossed the front once it is 1 d_i past it, so an ion that turns around
  in the front itself does not count. Where the shock re-forms, the front jumps ahead
  over ions that did not cross it; this is counted apart.
- An ion ahead of the front is turned back if it returns although its orbit in the
  uniform upstream field would have taken it away for good: waves have scattered it.
  Left out for runs with current sheets, where the upstream field is not uniform.
- An ion that the refresh band of the moving window stops becomes upstream plasma. It
  counts as a new ion from then on.

Needs `tracking = true` and `n_payloads_real = 1` for the ions; without them only the
first part, for all ions together. With a stride the maximum energy is that of the
ions written.

Write the ions every 0.25 / Omega_ci or more often, and the fields at least every
0.5 / Omega_ci. Crossings between two outputs are missed, and what an ion gains
meanwhile is placed halfway between its two positions.
In 1D at theta_Bn = 15 and 30, output every 1 / Omega_ci misses a third to a half of the
times that ions leave the front again, and puts much of the gain behind the front at
the front.
"""

import argparse
import os
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from downstream_cut import open_run  # noqa: E402

ABOVE = (5.0, 10.0, 20.0)  # [E_p]
NEAR = 10.0  # [d_i] spectra and fractions take the ions up to this far from the front
WIDTH = 5.0  # [d_e] n_i is averaged over this to find the front
ACROSS = 1.0  # [d_i] an ion has crossed the front when it is this far past it
JUMP = 2.0  # [d_i] the front has jumped if it moves this much more than usual between two outputs
AT_FRONT = 2.0  # [d_i] what an ion gains within this distance it gains at the front
E_BINS = np.geomspace(0.01, 100.0, 81)  # [E_p]
GROUPS = ("shock", "piston", "wall")
FRAMES = ("upstream frame", "shock frame")
N_TIMES = 5  # time intervals in the tables and spectra


# --------------------------------------------------------------------------- #
#  reading
# --------------------------------------------------------------------------- #


@lru_cache(maxsize=None)
def shock_csheet():
    """The analysis of pgens/shock_csheet, which knows its current sheets."""
    sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "shock_csheet"))
    import shock_csheet
    return shock_csheet


@lru_cache(maxsize=None)
def opened(d):
    """The run and its parameters, with those that open_run leaves out: the ion variables in the output and
    their stride, E_p, the direction of the upstream field, and the current sheets of a shock_csheet run."""
    run, m = open_run(d)
    m["sheets"] = None
    if run.a("setup.csheet_geometry") is not None or run.a("setup.x_cs") is not None:
        sheets = shock_csheet().Sheet(run)
        m["sheets"] = sheets if sheets.on else None
    th, ph = (np.radians(float(run.a(f"setup.{k}", 0))) for k in ("Btheta", "Bphi"))
    m["b"] = np.array([np.cos(th), np.sin(th) * np.sin(ph), np.sin(th) * np.cos(ph)])
    m["Ep"] = 1.0 / np.sqrt(1.0 - m["vp"] ** 2) - 1.0
    m["ions"] = set(run.variables("particles")) if run.files["particles"] else set()
    m["stride"] = int(run.a("output.particles.stride", 1))
    return run, m


def running_mean(a, n, periodic=False):
    """Mean over n cells along the last axis; outside the box a is 0, or periodic."""
    pad = [(0, 0)] * (a.ndim - 1)
    a = np.pad(a, pad + [(n // 2, n - 1 - n // 2)], mode="wrap" if periodic else "constant")
    c = np.cumsum(np.pad(a, pad + [(1, 0)]), axis=-1)
    return (c[..., n:] - c[..., :-n]) / n


def read_front(d, i):
    """Time, x_max and the front in every row of cells along x at field output i (nan: no front yet)."""
    run, m = opened(d)
    x, y = run.grid(i)
    if m["sheets"]:
        t, front = float(np.ravel(run.raw("fields", i, ["Time"])[0])[0]), shock_csheet().front_rows(run, m["sheets"], i)
        run._cache.clear()
        return t, x[-1] + 0.5 * (x[1] - x[0]), front
    n, t = run.f(i, "fN_2") / run.n_s0, float(np.ravel(run.raw("fields", i, ["Time"])[0])[0])
    run._cache.clear()
    dx = (x[-1] - x[0]) / (len(x) - 1)
    n = running_mean(n, max(1, round(WIDTH * run.de / dx)))
    if len(y) > 1:
        n = running_mean(n.T, max(1, round(WIDTH * run.de / (y[1] - y[0]))), periodic=True).T
    above = n > 2.0
    last = len(x) - 1 - np.argmax(above[:, ::-1], axis=1)
    return t, x[-1] + 0.5 * dx, np.where(above.any(axis=1), x[last], np.nan)


def between(t, times, rows):
    """rows[time, ...] at the time t (linear)."""
    j = min(max(int(np.searchsorted(times, t)), 1), len(times) - 1)
    w = min(max((t - times[j - 1]) / (times[j] - times[j - 1]), 0.0), 1.0)
    return (1 - w) * rows[j - 1] + w * rows[j]


def read_ions(d, track, times, i):
    """The ions of output i: distance d to the front [d_i] (> 0: ahead) and energy E in both frames [E_p]. To
    follow them also their number, label (time of the last reflection off the piston or wall) and flags. With
    track["with_y"] also y, from 0 to 1 over the height of the box."""
    run, m = opened(d)
    names = ["pX1_2", "pU1_2", "pU2_2", "pU3_2"]
    names += [k for k in ("pX2_2", "pIDX_2", "pPLDR0_2", "pRNK_2") if k in m["ions"]]
    p = dict(zip(names, (np.ravel(a) for a in run.raw("particles", i, names))))
    run._cache.clear()
    t, x, u = times[i], p["pX1_2"], np.array([p["pU1_2"], p["pU2_2"], p["pU3_2"]]).T
    g, vs, row, y = np.sqrt(1.0 + (u**2).sum(axis=1)), track["speed"], 0, np.zeros(len(x))
    if m["ny"] > 1:
        (y0, y1), n_rows = np.ravel(run.attrs["grid.extent"])[2:4], track["front"].shape[1]
        y = (p["pX2_2"] - y0) / (y1 - y0)
        row = np.clip((y * n_rows).astype(int), 0, n_rows - 1)
    ahead = x - between(t, track["t"], track["front"])[row]
    E = np.array([g - 1.0, (g - vs * u[:, 0]) / np.sqrt(1.0 - vs**2) - 1.0]) / m["Ep"]
    out = dict(t=t, d=(ahead / m["di"]).astype(np.float32), E=E.astype(np.float32))
    if track.get("with_y"):
        out["y"] = y.astype(np.float32)
    if not {"pIDX_2", "pPLDR0_2"} <= m["ions"]:
        return out

    # every rank counts its ions from 0; with a stride the output has the multiples of it
    out["ion"] = p["pIDX_2"].astype(np.int64) // m["stride"] * track["ranks"]
    if "pRNK_2" in p:
        out["ion"] += p["pRNK_2"].astype(np.int64)
    out["label"] = p["pPLDR0_2"].astype(np.float32)

    # did the front jump over the ion since the last output?
    t0, t1 = times[max(i - 1, 0)], times[min(i + 1, len(times) - 1)]
    now = np.flatnonzero((track["t"][1:] > t0 + 1e-3) & (track["t"][1:] < t + 1e-3))
    step = np.diff(track["front"], axis=0)[now] - (vs * np.diff(track["t"])[now])[:, None]
    jump = np.where(step > JUMP * m["di"], step, 0.0).sum(axis=0)[row]
    out["jumped"] = (ahead < -ACROSS * m["di"]) & (ahead + jump > -ACROSS * m["di"])

    # plasma at rest (below 5 thermal speeds) where the refresh band has been since the last output, or as far
    # from there as it can have drifted
    v_th = np.sqrt(m["T0"] * m["ratio"] / m["mime"])
    band = between(t0, track["t"], track["edge"]) - m["ds"]
    out["at_rest"] = (g - 1.0 < 12.5 * v_th**2) & (x > band - m["dx"] - 0.2 * m["di"] - 4.0 * v_th * (t - t0))

    # orbit in the uniform upstream field, after a time s:
    # x + along s + (perp sin(w s) + cross (1 - cos(w s))) / w
    v, w = u / g[:, None], m["wci"] / g
    b = np.array([1.0, 0.0, 0.0]) if m["sheets"] else m["b"]  # no uniform field: a straight line
    along = (v @ b) * b[0]
    perp, cross = v[:, 0] - along, v[:, 1] * b[2] - v[:, 2] * b[1]
    out["escaping"] = np.zeros(len(x), bool)
    if not m["sheets"]:
        # does it stay ahead of the front? ws: w s where the two are closest
        away = along - vs
        ws = np.arctan2(cross, perp) - np.arccos(np.clip(-away / np.hypot(perp, cross), -1.0, 1.0))
        ws = np.mod(ws, 2.0 * np.pi)
        closest = ahead + (away * ws + perp * np.sin(ws) + cross * (1.0 - np.cos(ws))) / w
        out["escaping"] = (ahead > 0) & (away > 0) & (closest > 0)
    # does it touch x_max since the last output, or before the next one?
    for flag, end in (("from_edge", t0), ("to_edge", t1)):
        s = np.linspace(0.0, end - t, 41)[:, None]
        edge = np.interp(t + s, track["t"], track["edge"])
        k = np.flatnonzero((ahead > 0) & (g - 1.0 > m["Ep"]) & (x + abs(end - t) > edge.min()))
        path = along[k] * s + (perp[k] * np.sin(w[k] * s) + cross[k] * (1.0 - np.cos(w[k] * s))) / w[k]
        out[flag] = np.zeros(len(x), bool)
        out[flag][k] = (x[k] + path > edge).any(axis=0)
    return out


# --------------------------------------------------------------------------- #
#  following the ions
# --------------------------------------------------------------------------- #

# an ion at the last output, with its highest energies so far (top) and, for the last time it was ahead of the
# front, how far it got and whether it was escaping
STATE = np.dtype([("ion", "i8"), ("side", "i1"), ("group", "i1"), ("label", "f4"), ("d", "f4"), ("E", "f4", 2),
                  ("top", "f4", 2), ("far", "f4"), ("escaping", "?"), ("to_edge", "?"), ("y", "f4")])
UPSTREAM = np.array([(0, 1, 0, 0.0, np.nan, (0.0, 0.0), (0.0, 0.0), 0.0, False, False, 0.0)], STATE)
CROSSING = np.dtype([("who", "i8"), ("t", "f8"), ("out", "?"), ("jumped", "?"), ("E", "f4", 2), ("far", "f4"),
                     ("escaping", "?"), ("y", "f4")])


def follow(outs, formed):
    """Goes through the outputs in time and gives every ion in them an index `who`, new after the refresh band has
    stopped it, and its `group`. Returns the crossings of the front, sorted by ion and time, and the last state of
    every ion."""
    index = np.arange(1 + max(int(o["ion"].max()) for o in outs))
    state, crossings, t0 = np.repeat(UPSTREAM, len(index)), [], outs[0]["t"]
    for o in outs:
        was = state[index[o["ion"]]]
        stopped = (o["at_rest"] & (was["E"][:, 0] > 1.0) & (was["d"] > 0)) | (o["label"] < was["label"])
        index[o["ion"][stopped]] = len(state) + np.arange(stopped.sum())
        state = np.append(state, np.repeat(UPSTREAM, stopped.sum()))
        was[stopped] = UPSTREAM
        was["label"][stopped] = o["label"][stopped]  # the old one, without compensate_stopped_ions
        who, now = index[o["ion"]], was.copy()
        for key in ("ion", "d", "label", "to_edge") + ("y",) * ("y" in o):
            now[key] = o[key]
        now["E"] = o["E"].T
        now["top"] = np.maximum(was["top"], now["E"])

        reflected = (was["group"] == 0) & (o["label"] > was["label"])
        now["group"][reflected] = np.where(o["label"][reflected] <= formed, 1, 2)
        now["group"][o["from_edge"] | was["to_edge"]] = 2

        now["side"][o["d"] > ACROSS] = 1
        now["side"][o["d"] < -ACROSS] = -1
        ahead = was["side"] > 0
        now["far"][ahead] = np.maximum(was["far"], o["d"])[ahead]
        now["escaping"][ahead] |= o["escaping"][ahead]
        k = np.flatnonzero((now["side"] != was["side"]) & np.isfinite(was["d"]))
        w = np.clip(was["d"][k] / (was["d"][k] - o["d"][k]), 0.0, 1.0)[:, None]  # when it was at the front
        c = np.zeros(len(k), CROSSING)
        c["who"], c["out"], c["jumped"], c["t"] = who[k], ~ahead[k], o["jumped"][k], t0 + w[:, 0] * (o["t"] - t0)
        c["E"] = (1 - w) * was["E"][k] + w * now["E"][k]
        c["far"], c["escaping"] = now["far"][k], now["escaping"][k]
        dy = now["y"][k] - was["y"][k]
        c["y"] = np.mod(was["y"][k] + w[:, 0] * (dy - np.round(dy)), 1.0)  # y is periodic
        crossings.append(c)
        now["escaping"][k[c["jumped"]]] = False  # it did not come back, the front caught it
        k = k[c["out"]]
        now["far"][k], now["escaping"][k] = o["d"][k], o["escaping"][k]

        state[who] = now
        o["who"], o["group"], t0 = who.astype(np.int32), now["group"], o["t"]
        for key in ("ion", "label", "jumped", "at_rest", "escaping", "to_edge", "from_edge"):
            del o[key]
    c = np.concatenate(crossings)
    return c[np.lexsort((c["t"], c["who"]))], state


def exits(crossings):
    """The crossings in which an ion leaves the front upstream (far, escaping: since it left the last time), which
    one it is for this ion (1, 2, ...), and whether its energy has risen from each one to the next, in both frames."""
    x = crossings[crossings["out"]]
    i = np.arange(len(x))
    first = np.r_[True, x["who"][1:] != x["who"][:-1]][: len(x)]
    number = i - np.maximum.accumulate(np.where(first, i, 0)) + 1
    rising = np.ones(len(x), bool)
    for n in range(2, number.max(initial=0) + 1):
        k = np.flatnonzero(number == n)
        rising[k] = rising[k - 1] & (x["E"][k] > x["E"][k - 1]).all(axis=1)
    return x, number, rising


def tracks(outs, who):
    """Distance to the front (time, ion) and energies (frame, time, ion) of the ions `who`; nan where they are not
    in the output."""
    where = np.full(1 + max(int(o["who"].max()) for o in outs), -1)
    where[who] = np.arange(len(who))
    d = np.full((len(outs), len(who)), np.nan, np.float32)
    E = np.full((2, len(outs), len(who)), np.nan, np.float32)
    for i, o in enumerate(outs):
        k = where[o["who"]]
        d[i, k[k >= 0]], E[:, i, k[k >= 0]] = o["d"][k >= 0], o["E"][:, k >= 0]
    return d, E


def most_energetic(ions, n):
    """The n ions of the group shock with the highest energy in the upstream frame."""
    shock = np.flatnonzero(ions["group"] == 0)
    return shock[np.argsort(-ions["top"][shock, 0], kind="stable")[:n]]


def gains(d, E):
    """Energy gained from one output to the next until the ion has its highest energy, and the distance to the
    front meanwhile: (time, ion)."""
    before = np.arange(len(E) - 1)[:, None] < np.nanargmax(E, axis=0)
    return np.where(before, np.nan_to_num(np.diff(E, axis=0)), 0.0), 0.5 * (d[1:] + d[:-1])


# --------------------------------------------------------------------------- #
#  one run
# --------------------------------------------------------------------------- #


def sums(o):
    """Of one output, for the places ahead of the front, behind it (both up to NEAR) and the whole box: spectra,
    highest energies, and numbers and energies above the thresholds, [place, frame, group, ...], and the totals
    of all ions, [place, frame]."""
    r = dict(t=o["t"], spec=np.zeros((3, 2, 3, len(E_BINS) - 1)), top=np.zeros((3, 2, 3)), n_all=np.zeros((3, 2)),
             e_all=np.zeros((3, 2)), n=np.zeros((3, 2, 3, len(ABOVE))), e=np.zeros((3, 2, 3, len(ABOVE))))
    group = o.get("group", np.zeros(len(o["d"]), np.int8))
    for z, place in enumerate(((o["d"] > 0) & (o["d"] < NEAR), (o["d"] < 0) & (o["d"] > -NEAR), slice(None))):
        for f in (0, 1):
            E = o["E"][f][place].astype(float)
            r["n_all"][z, f], r["e_all"][z, f] = len(E), E.sum()
            for j in range(3):
                Ej = E[group[place] == j]
                r["spec"][z, f, j], r["top"][z, f, j] = np.histogram(Ej, E_BINS)[0], Ej.max(initial=0.0)
                for a, limit in enumerate(ABOVE):
                    r["n"][z, f, j, a], r["e"][z, f, j, a] = (Ej > limit).sum(), Ej[Ej > limit].sum()
    return r


def load(d, pool, formed, with_y=False):
    """The front, the ions and what follows from them for the run d. with_y: also where the ions are along y."""
    run, m = opened(d)
    if not m["ions"]:
        sys.exit(f"{d} has no particle output")
    read = pool.map(partial(read_front, d), range(len(run.files["fields"])), chunksize=4)
    t, edge, front = (np.array(v) for v in zip(*read))
    piston = np.array([run.piston_x(v) - run.cut_x(v) for v in t])  # its own path, also after a cut
    front = np.where(np.isfinite(front), front, piston[:, None])
    apart = np.flatnonzero(front.mean(axis=1) - piston > 2.0 * m["vp"] / m["wci"])
    formed = formed / m["wci"] if formed is not None else t[apart[0]] if len(apart) else np.inf
    fit = t >= (formed if (t >= formed).sum() > 3 else 0.5 * t[-1])
    speed = np.polyfit(t[fit], front[fit].mean(axis=1), 1)[0]
    ranks = 1 + int(run.raw("particles", 0, ["pRNK_2"])[0].max()) if "pRNK_2" in m["ions"] else 1
    run._cache.clear()
    track, times = dict(t=t, edge=edge, front=front, speed=speed, ranks=ranks, with_y=with_y), run.times("particles")
    use = np.flatnonzero(times < t[-1] + 1e-3)
    outs = list(pool.map(partial(read_ions, d, track, times), use, chunksize=2))

    r = dict(name=os.path.basename(d), m=m, track=track, formed=formed, outs=outs, followed="ion" in outs[0],
             theta=m["sheets"].theta if m["sheets"] else float(run.a("setup.Btheta", 0)), window=run.window)
    r["norm"] = m["stride"] * m["dx"] / (0.5 * m["ppc"] * m["ny"] * m["di"])  # one ion written, in n_0 d_i
    if r["followed"]:
        r["crossings"], r["ions"] = follow(outs, formed)
    parts = [sums(o) for o in outs]
    r["sums"] = {k: np.array([p[k] for p in parts]) for k in parts[0]}
    t = r["t"] = r["sums"]["t"] * m["wci"]
    r["every"] = np.median(np.diff(t)) if len(t) > 1 else np.nan
    edges, digits = np.linspace(0.0, t[-1], N_TIMES + 1), 0 if t[-1] > 2 * N_TIMES else 1
    r["parts"] = [(f"{a:.{digits}f}-{b:.{digits}f}", np.flatnonzero((t > a + 1e-3) & (t < b + 1e-3)))
                  for a, b in zip(edges[:-1], edges[1:])]
    r["parts"] = [(label, k) for label, k in r["parts"] if len(k)]
    return r


# --------------------------------------------------------------------------- #
#  tables
# --------------------------------------------------------------------------- #


def join(v, fmt="{:.2g}"):
    return " / ".join(fmt.format(x) for x in v)


def table(head, rows):
    lines = [head, ["---"] * len(head)] + rows
    return ["| " + " | ".join(map(str, line)) + " |" for line in lines] + [""]


def describe(r):
    """The run in a few sentences."""
    m, v = r["m"], r["track"]["speed"] / r["m"]["vp"]
    formed = f"has formed at t = {r['formed'] * m['wci']:.1f}" if np.isfinite(r["formed"]) else "has not formed yet"
    text = (f"theta_Bn = {r['theta']:g}, {'moving window' if r['window'] else 'fixed box'} of "
            f"{r['track']['edge'][0] / m['di']:.0f} `d_i`, to t = {r['t'][-1]:.0f}. The shock {formed}; the front "
            f"moves at {v:.2f} `v_p`, so one specular reflection off it gives an ion at rest {4 * v**2:.1f} `E_p` in "
            f"the upstream frame. Ions written every {r['every']:.2g}/`Omega_ci`"
            + (f", one in {m['stride']}" if m["stride"] > 1 else "")
            + ". Times in 1/`Omega_ci`, distances in `d_i`, energies in `E_p`.")
    if m["sheets"]:
        text += (" The upstream holds current sheets" + (f" tilted by {m['sheets'].tilt:g} deg" if m["sheets"].tilted else "") +
                 ": the front is where `n_i` is twice the density loaded there, and whether waves have turned an ion back is "
                 "left out, as that test needs a uniform upstream field.")
    if not r["followed"]:
        text += " The ions have no number or no label: they cannot be followed, and \"shock\" stands for all ions."
    return [f"# Ion acceleration in {r['name']}", "", text, ""]


def energetic(r):
    """Highest energies, numbers and fractions against time."""
    s = r["sums"]
    out = ["## Energetic ions", "",
           "Means over the time interval, for the maximum the highest value in it. Three numbers: ions above "
           f"{join(ABOVE, '{:g}')} `E_p`. Fractions: ions of the group shock within {NEAR:g} `d_i` of the front, in % "
           "of all ions there and of their energy.", ""]
    head = ["t", "maximum: shock / piston / wall", "shock [`n_0 d_i`]", "piston", "wall", "ahead: % of the ions",
            "% of the energy", "behind: % of the ions", "% of the energy"]
    for f, frame in enumerate(FRAMES):
        rows = []
        for label, k in r["parts"]:
            row = [label, join(s["top"][k][:, 2, f].max(axis=0), "{:.1f}")]
            row += [join(r["norm"] * s["n"][k][:, 2, f, j].mean(axis=0)) for j in range(3)]
            for z in (0, 1):
                for part, total in ((s["n"], s["n_all"]), (s["e"], s["e_all"])):
                    row.append(join(100 * part[k][:, z, f, 0].sum(axis=0) / max(total[k][:, z, f].sum(), 1e-30)))
            rows.append(row)
        out += [f"In the {frame}:", ""] + table(head, rows)
    return out


def by_place(d, E):
    """Energy that every ion gains until it has its highest energy: ahead of the front, at it and behind it."""
    gain, at = gains(d, E)
    return [(gain * z).sum(axis=0) for z in (at > AT_FRONT, np.abs(at) <= AT_FRONT, at < -AT_FRONT)]


def followed(r):
    """What the ions followed by number tell."""
    c, ions, outs = r["crossings"], r["ions"], r["outs"]
    n, left, caught = (np.bincount(c["who"][k], minlength=len(ions)) for k in (~c["jumped"], c["out"], c["jumped"]))
    met, shock = n + caught > 0, ions["group"] == 0
    out = ["## Crossings of the front", "",
           "Ions by how often they have crossed the front, for the highest energy they reach in the upstream frame."
           + (" Ions written." if r["m"]["stride"] > 1 else ""), ""]
    rows = []
    for j, group in enumerate(GROUPS):
        for limit in (0.0,) + ABOVE:
            k = (ions["group"] == j) & ((ions["top"][:, 0] > limit) if limit else met)
            rows.append([group, f"above {limit:g} `E_p`" if limit else "all that met it", k.sum()]
                        + list(np.bincount(np.minimum(n[k], 6), minlength=7)) + [(caught[k] > 0).sum()])
    out += table(["group", "energy", "ions", "0", "1", "2", "3", "4", "5", "6 or more", "front jumped over them"], rows)

    out += ["## Highest energy, by how often an ion has left the front upstream", "",
            "Group shock: median / 90% / maximum.", ""]
    rows = []
    for k in range(7):
        w = shock & met & ((left == k) if k < 6 else (left >= k))
        if w.any():
            rows.append([k if k < 6 else "6 or more", w.sum()]
                        + [join(np.quantile(ions["top"][w, f], (0.5, 0.9, 1.0)), "{:.1f}") for f in (0, 1)])
    out += table(["times", "ions"] + list(FRAMES), rows)

    out += ["## From one exit to the next", "",
            "Every time an ion of the group shock leaves the front upstream: its energy, median / 90% / maximum, and "
            "what happened since it left the last time. Gain: ratio of the two energies, median and middle 80%, and "
            "how many of the ions gained." + " Turned back: by waves, from an orbit that would have taken it away for good."
            * (not r["m"]["sheets"]), ""]
    x, number, rising = exits(c[shock[c["who"]]])
    rows = []
    for k in range(1, 9):
        w = np.flatnonzero(number == k)
        if len(w) > (9 if k > 1 else 0):
            row = [k, len(w), f"{100 * len(w) / (shock & met).sum():.2g}%"]
            for f in (0, 1):
                row.append(join(np.quantile(x["E"][w, f], (0.5, 0.9, 1.0)), "{:.1f}"))
                if k > 1:
                    gain = x["E"][w, f] / x["E"][w - 1, f]
                    low, mid, high = np.quantile(gain, (0.1, 0.5, 0.9))
                    row.append(f"{mid:.2f} ({low:.2f} to {high:.2f}), {100 * (gain > 1).mean():.0f}%")
                else:
                    row.append("")
            if k > 1:
                time = (x["t"][w] - x["t"][w - 1]) * r["m"]["wci"]
                row += [rising[w].sum(), f"{np.median(time):.1f}", f"{np.median(x['far'][w]):.1f}",
                        f"{100 * x['escaping'][w].mean():.0f}%"]
            rows.append(row + [""] * (11 - len(row)))
    head = ["exit", "ions", "of all that met the front", "energy, upstream frame", "gain", "energy, shock frame",
            "gain", "gained every time in both", "time since", "farthest ahead", "turned back"]
    n_cols = len(head) - bool(r["m"]["sheets"])
    out += table(head[:n_cols], [row[:n_cols] for row in rows])

    out += ["## Where the energy comes from", "",
            f"Mean energy that an ion of the group shock gains until it has its highest energy: more than {AT_FRONT:g} "
            f"`d_i` ahead of the front, within {AT_FRONT:g} `d_i` of it, and more than that behind it. In the shock "
            "frame the upstream plasma has an electric field, in the upstream frame it has none.", ""]
    rows = []
    for f, frame in enumerate(FRAMES):
        for limit in ABOVE:
            who = np.flatnonzero(shock & (ions["top"][:, f] > limit))
            if len(who):
                d, E = tracks(outs, who)
                rows.append([frame, f"above {limit:g}", len(who)] + [f"{g.mean():+.1f}" for g in by_place(d, E[f])])
    out += table(["frame", "ions", "number", "ahead", "at the front", "behind"], rows)

    several = r["track"]["ranks"] > 1
    out += ["## The ions with the highest energy", "",
            f"Group shock, upstream frame. Ion: `pIDX_2`{' (`pRNK_2`)' * several}. Gained: ahead of the front / at it "
            "/ behind it, until the ion has its highest energy.", ""]
    best, rows = most_energetic(ions, 10), []
    d, E = tracks(outs, best)
    for i, gained in zip(best, np.transpose(by_place(d, E[0]))):
        ion, rank = divmod(ions["ion"][i], r["track"]["ranks"])
        mine = c[c["who"] == i]
        rows.append([f"{ion * r['m']['stride']}" + f" ({rank})" * several, f"{ions['top'][i, 0]:.1f}", n[i], caught[i],
                     join(mine["E"][mine["out"], 0], "{:.1f}"), join(gained, "{:+.1f}")])
    return out + table(["ion", "highest energy", "crossings", "front jumped over it", "energy at each exit",
                        "gained"], rows)


ONE_LINE = ["run", "theta_Bn", "box [`d_i`]", "ions every", "maximum (upstream / shock frame)", "t",
            "above 5 / 10 / 20 `E_p` [`n_0 d_i`]", "same, shock frame", "left the front twice or more",
            "gain per exit (10% / median / 90%)", "same, shock frame", "gained at every one of 2 / 3 / 4 exits"]


def one_line(r):
    """The run in the comparison of several runs."""
    s, (label, k) = r["sums"], r["parts"][-1]
    row = [r["name"], f"{r['theta']:g}", f"{r['track']['edge'][0] / r['m']['di']:.0f}" + " (window)" * r["window"],
           f"{r['every']:.2g}", join(s["top"][:, 2, :, 0].max(axis=0), "{:.1f}"), label]
    row += [join(r["norm"] * s["n"][k][:, 2, f, 0].mean(axis=0)) for f in (0, 1)]
    if not r["followed"]:
        return row + [""] * 4
    x, number, rising = exits(r["crossings"][r["ions"]["group"][r["crossings"]["who"]] == 0])
    again = np.flatnonzero(number > 1)
    if not len(again):
        return row + ["none"] + [""] * 3
    who, gain = np.unique(x["who"][again]), x["E"][again] / x["E"][again - 1]
    row.append(f"{len(who)}, up to {r['ions']['top'][who, 0].max():.1f} `E_p`")
    row += [join(np.quantile(gain[:, f], (0.1, 0.5, 0.9)), "{:.2f}") for f in (0, 1)]
    return row + [join([(rising & (number == n)).sum() for n in (2, 3, 4)], "{}")]


# --------------------------------------------------------------------------- #
#  figures
# --------------------------------------------------------------------------- #

BLUES = ["#84b9f3", "#519ced", "#257de0", "#1757ac", "#0e3d7e"]  # time
COLOURS = ["#257de0", "#f47230", "#00b894", "#6a4ce2"]
INK, GREY = "#191919", "#666666"


def style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 10, "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#c2c2c2", "axes.grid": True, "grid.color": "#e7e7e7", "grid.linewidth": 0.6,
        "axes.axisbelow": True, "xtick.color": GREY, "ytick.color": GREY, "legend.frameon": False,
        "legend.fontsize": 8})
    return plt


def save(fig, title, path, bottom=0.0):
    fig.suptitle(title, x=0.01, ha="left")
    fig.tight_layout(rect=(0, bottom, 1, 1))
    fig.savefig(path, dpi=110)


def positive(a):
    return np.where(a > 0, a, np.nan)


def plot_spectra(r, path):
    """Spectra ahead of and behind the front in both frames; highest energy, numbers and energy share against time."""
    plt, s, t = style(), r["sums"], r["t"]
    E, width = np.sqrt(E_BINS[1:] * E_BINS[:-1]), np.log(E_BINS[1] / E_BINS[0])
    fig, axs = plt.subplot_mosaic("AAABBB;CCCDDD;EEFFGG", figsize=(12, 12))
    for (z, f), ax in zip(((0, 0), (0, 1), (1, 0), (1, 1)), (axs[k] for k in "ABCD")):
        for (label, k), colour in zip(r["parts"], BLUES):
            spec = s["spec"][k][:, z, f].sum(axis=0) / max(s["n_all"][k][:, z, f].sum(), 1) / width  # [group, energy]
            ax.loglog(E, positive(spec[0]), color=colour, lw=1.6, label=f"t = {label}")
        for j in (1, 2):
            if spec[j].any():
                ax.loglog(E, positive(spec[j]), color=COLOURS[j], lw=1.4, ls="--", label=f"{GROUPS[j]}, t = {label}")
        ax.set(xlim=(0.02, 60), ylim=(3e-6, 3), xlabel=f"energy in the {FRAMES[f]} [$E_p$]",
               ylabel="$E\\,f(E)$, 1 for all ions there",
               title=f"{NEAR:g} $d_i$ {('ahead of', 'behind')[z]} the front, {FRAMES[f]}")
    handles = {h.get_label(): h for ax in axs.values() for h in ax.lines}
    fig.legend(handles.values(), handles.keys(), loc="upper right", ncols=len(handles))

    for f, ls in enumerate(("--", "-")):
        axs["E"].semilogy(t, positive(s["top"][:, 2, f, 0]), color=INK, ls=ls, lw=1.4)
    for a, (limit, colour) in enumerate(zip(ABOVE, COLOURS)):
        n = r["norm"] * s["n"][:, 2, 0, :, a]
        share = 100 * s["e"][:, 1, :, 0, a] / np.maximum(s["e_all"][:, 1], 1e-30)
        for k, y, ls in (("F", n[:, 0], "-"), ("F", n[:, 1:].sum(axis=1), ":"),
                         ("G", share[:, 1], "-"), ("G", share[:, 0], "--")):
            axs[k].semilogy(t, positive(y), color=colour, ls=ls, lw=1.4, label=f"above {limit:g} $E_p$")
    axs["E"].set(ylabel="highest energy [$E_p$]", title="Highest energy, shock frame\n(dashed: upstream frame)")
    axs["F"].set(ylabel="ions in the box [$n_0 d_i$]",
                 title="Energetic ions, upstream frame" + "\n(dotted: piston and wall)" * r["followed"])
    axs["G"].set(ylabel="% of the ion energy",
                 title=f"Their energy {NEAR:g} $d_i$ behind the front, shock frame\n(dashed: upstream frame)")
    for k in "EFG":
        axs[k].set(xlabel="$t\\,\\Omega_{ci}$", xlim=(0, np.ceil(t[-1])))
    fig.legend(handles=axs["F"].lines[::2], loc="lower right", ncols=len(ABOVE))
    save(fig, f"{r['name']}: {'ions of the group shock' if r['followed'] else 'all ions'}", path, bottom=0.02)
    plt.close(fig)


def plot_tracks(r, path):
    """The ions with the highest energy, where the energetic ones gain their energy, and the energy at every exit."""
    plt, c, ions, t = style(), r["crossings"], r["ions"], r["t"]
    shock = np.flatnonzero(ions["group"] == 0)
    x, number, _ = exits(c[ions["group"][c["who"]] == 0])
    fig, ((energy, place), (distance, steps)) = plt.subplots(2, 2, figsize=(12, 7.5))

    best = most_energetic(ions, len(COLOURS))
    d, E = tracks(r["outs"], best)
    for k, colour in enumerate(COLOURS[: len(best)]):
        mine = x[x["who"] == best[k]]
        for ax, line, dots in ((energy, E[0, :, k], mine["E"][:, 0]), (distance, d[:, k], np.zeros(len(mine)))):
            ax.plot(t, line, color=colour, lw=1.4)
            ax.plot(mine["t"] * r["m"]["wci"], dots, "o", color=colour, ms=6, mec="white")
    distance.axhline(0, color=INK, lw=0.8)
    energy.set(ylabel="energy, upstream frame [$E_p$]", xlim=(0, np.ceil(t[-1])),
               title="The ions with the highest energy (dots: they leave the front upstream)")
    distance.set(xlabel="$t\\,\\Omega_{ci}$", ylabel="distance ahead of the front [$d_i$]", xlim=(0, np.ceil(t[-1])))

    bins = np.arange(-20.5, 21.0)
    for f, frame in enumerate(FRAMES):
        who = shock[ions["top"][shock, f] > ABOVE[1]]
        if len(who):
            d, E = tracks(r["outs"], who)
            gain, at = gains(d, E[f])
            gain, at = gain[gain != 0], at[gain != 0]
            place.plot(0.5 * (bins[1:] + bins[:-1]), np.histogram(at, bins, weights=gain)[0] / len(who),
                       color=COLOURS[f], lw=1.6, label=f"{frame} ({len(who)} ions)")
            place.legend()
    place.axvline(0, color=INK, lw=0.8)
    place.set(xlabel="distance ahead of the front [$d_i$]", ylabel="energy gained per ion and $d_i$ [$E_p$]",
              title=f"Where the ions gain energy that get above {ABOVE[1]:g} $E_p$")

    shown = [k for k in range(1, 9) if (number == k).sum() > 9]
    for k in shown:
        v = x["E"][number == k]
        for f, frame in enumerate(FRAMES):
            at, colour = k + 0.16 * (f - 0.5), COLOURS[f]
            steps.plot([at, at], np.quantile(v[:, f], (0.1, 0.9)), color=colour, lw=2)
            steps.plot(at, np.median(v[:, f]), "o", color=colour, ms=8, mec="white", label=frame if k == 1 else None)
            steps.plot(at, v[:, f].max(), "_", color=colour, ms=10, mew=1.5)
        steps.annotate(f"{len(v)} ions", (k, v.max()), xytext=(0, 5), textcoords="offset points", ha="center",
                       fontsize=8, color=GREY)
    if shown:
        steps.set(xticks=shown, xlim=(0.5, max(shown[-1], 3) + 0.5), ylim=(0, 1.3 * x["E"].max()))
        steps.legend(loc="upper left", ncols=2)
    steps.set(xlabel="how many times the ion has left the front upstream", ylabel="energy then [$E_p$]",
              title="Energy at each exit: median, middle 80%, maximum")
    save(fig, f"{r['name']}: ions never touched by the piston or a wall", path)
    plt.close(fig)


def main():
    warnings.filterwarnings("ignore", "Mean of empty slice|All-NaN|invalid value|divide by zero", RuntimeWarning)
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("runs", nargs="+", help="output folders")
    p.add_argument("--out", help="folder for the tables and figures (default: the folder that holds RUN)")
    p.add_argument("--formed", type=float, help="time from which the shock has formed [1/Omega_ci]")
    p.add_argument("--jobs", type=int, default=4, help="processes that read the output (default 4)")
    a = p.parse_args()

    def write(lines, path):
        print("\n".join(lines))
        with open(path, "w") as f:
            f.write("\n".join(lines))

    rows = []
    with ProcessPoolExecutor(a.jobs) as pool:
        for d in (os.path.abspath(v) for v in a.runs):
            r = load(d, pool, a.formed)
            out = a.out or os.path.dirname(d)
            os.makedirs(out, exist_ok=True)
            path = os.path.join(out, r["name"])
            write(describe(r) + energetic(r) + (followed(r) if r["followed"] else []), f"{path}_acceleration.md")
            plot_spectra(r, f"{path}_spectra.png")
            if r["followed"]:
                plot_tracks(r, f"{path}_tracks.png")
            rows.append(one_line(r))
    if len(rows) > 1:
        title = ["# Comparison of the runs (ions of the group shock)", ""]
        write(title + table(ONE_LINE, rows), os.path.join(out, "acceleration_runs.md"))


if __name__ == "__main__":
    main()
