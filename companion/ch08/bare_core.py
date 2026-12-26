"""The bare core of the migration lessons: three questions about size.

  kernel    the fast non-leakage probability from an INFINITE-medium simulation:
            the mean of sin(Br)/(Br) over the distances r at which neutrons reach
            0.625 eV. No box, no edge. It is compared with the share of neutrons
            that reach 0.625 eV in the simulated box, for several sizes.
  cells     the box with 30 and with 25 grid cells
  cylinder  the radius at which the simulated bare cylinder, 60 cm high, has k = 1,
            beside the radius that the hand formula gives

What differs between the two routes of `kernel`: one has a real edge and a source
shape that the neutrons make themselves; the other has neither, only B. What is
the same: the cross sections and the rules of the collision.

    python companion/ch08/bare_core.py
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from common import data, model
from leak_mc import N_GEN, N_SKIP, mixture_age, mixture_scatterers, routes, run
from story import sampler
from we6_nonleakage import solve as solve6
from homayoun.report import Report, write_csv

OUT = "companion/ch08/expected/"


def distances(n, seed, nuclides, Ec, E0=None):
    """Distance from the source at the last collision above Ec ends below it."""
    rng = np.random.default_rng(seed)
    E = sampler()(rng, n) if E0 is None else np.full(n, float(E0))
    pos, w = np.zeros((n, 3)), rng.normal(size=(n, 3))
    w /= np.linalg.norm(w, axis=1)[:, None]
    live = np.arange(n)
    while live.size:
        sig = np.array([f(E[live]) for _, f in nuclides])
        st = sig.sum(0)
        pos[live] += w[live] * (-np.log(rng.random(live.size)) / st)[:, None]
        which = (rng.random(live.size)[None, :] > np.cumsum(sig, 0) / st).sum(0)
        A = np.array([a for a, _ in nuclides])[which]
        mu = 2 * rng.random(live.size) - 1
        a_ = ((A - 1) / (A + 1)) ** 2
        w[live] = model.rotate(w[live], (1 + A * mu) / np.sqrt(A * A + 2 * A * mu + 1), rng)
        E[live] *= ((1 + a_) + (1 - a_) * mu) / 2
        live = live[E[live] > Ec]
    return np.sqrt((pos ** 2).sum(1))


def kernel_mean(r, B2):
    x = math.sqrt(B2) * r
    y = np.sinc(x / math.pi)                              # sin(x)/x
    return float(y.mean()), float(y.std(ddof=1) / math.sqrt(len(y)))


def grid():
    px, py = [float(v) / 10 for v in str(data.reg("hrr.pitch")).split("x")]
    nx, ny = [int(v) for v in str(data.reg("hrr.grid")).split("x")]
    return px, py, nx, ny, float(data.reg("hrr.active_height")) / 10


def main():
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    px, py, nx, ny, H = grid()
    box = (nx * px, ny * py, H)
    r = Report()
    n = 400000
    dist = distances(n, 707, mixture_scatterers(), Ec)
    tau = float((dist ** 2).mean() / 6)
    r.line(f"infinite medium, {n} fission neutrons, no absorption")
    r.kv("<r^2>/6", tau, ".1f", "cm2")
    r.kv("statistical error", float((dist ** 2).std(ddof=1) / 6 / math.sqrt(n)), ".2f", "cm2")
    k0, _, q0, f0, _ = run(None, gens=25, skip=2)
    rt = routes(box)
    d_th, d_f = rt[0][1], rt[1][1]
    r.line()
    r.line("fast non-leakage: simulated box against the mean of sin(Br)/(Br)")
    r.line(f"edge distance {d_f:.2f} cm; box = factor x ({box[0]:.1f}, {box[1]:.1f}, {box[2]:.1f}) cm")
    r.line(f"{N_GEN - N_SKIP} counted generations of 40000 for each box")
    rows = []
    for name, f in (("0.5", 0.5), ("0.7", 0.7), ("25 cells", None), ("1", 1.0), ("1.3", 1.3), ("2", 2.0)):
        b = (5 * px, 5 * py, H) if f is None else tuple(f * v for v in box)
        k, ek, q, eq, _ = run(b)
        B2 = model.buckling_box(*[v + 2 * d_f for v in b])
        m, em = kernel_mean(dist, B2)
        rows.append([name, B2, q / q0, eq / q0, m, em, 1 / (1 + B2 * tau), math.exp(-B2 * tau), k, ek])
    r.table(["size", "B2 1/cm2", "box", "+-", "kernel", "+-", "1/(1+x)", "exp(-x)", "k box"],
            [x[:9] for x in rows], ["", ".5f", ".3f", ".4f", ".3f", ".4f", ".3f", ".3f", ".3f"])
    r.line("box: share that reaches 0.625 eV; kernel: mean of sin(Br)/(Br); x = B2 tau")
    r.kv("largest standard error of k in this table", max(x[9] for x in rows), ".4f")
    B2 = model.buckling_box(*[v + 2 * d_th for v in box])
    m, em = kernel_mean(dist, B2)
    r.kv(f"factor 1 with the thermal edge distance {d_th:.2f} cm: kernel mean", m, ".3f")
    r.line()
    r.line("bare cylinder, height 60 cm, sharp edge")
    rows, pts = [], []
    s = solve6()
    for R in (21.4, 22.7, 24.4):
        k, ek, _, _, _ = run(None, cyl=(R, H))
        pts.append((R, k))
        rows.append([R, k, ek, math.pi * R * R / (px * py)])
    r.table(["R cm", "k", "+-", "elements of area"], rows, [".1f", ".3f", ".4f", ".1f"])
    c = np.polyfit([p[1] for p in pts], [p[0] for p in pts], 2)
    Rc = float(np.polyval(c, 1.0))
    r.kv("critical radius of the simulation", Rc, ".1f", "cm")
    r.kv("its area in grid cells", math.pi * Rc ** 2 / (px * py), ".1f")
    # the hand formula of the worked example, k = k_inf/((1 + B2 tau)(1 + B2 L2))
    for lab, t, d in (("formula, simulated age, fast edge distance", tau, d_f),
                      ("formula, theory age, thermal edge distance", s["rows"][0][1], d_th)):
        Bc2 = brentq(lambda x: s["k_inf"] / ((1 + x * t) * (1 + x * s["L2"])) - 1, 1e-5, 0.2)
        Bz2 = (math.pi / (H + 2 * d)) ** 2
        R = 2.405 / math.sqrt(Bc2 - Bz2) - d
        r.kv(lab + ": R", R, ".1f", "cm")
        r.kv("   grid cells", math.pi * R ** 2 / (px * py), ".1f")
    r.save(OUT + "bare_core.txt")
    # the mark in fig-ch08-nonleak: fast edge distance and simulated age
    x = tau * model.buckling_box(*[v + 2 * d_f for v in box])
    write_csv("diagrams/data/ch08-nonleak-mark.csv", ["x", "y"], [[x, 0.0], [x, 1.05]])


if __name__ == "__main__":
    main()
