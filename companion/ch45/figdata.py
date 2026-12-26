"""Plot data of the Chapter 45 figures that no lesson program writes."""
import math
from statistics import NormalDist

import numpy as np

import common as c
import model as m
import story as s
from homayoun.report import write_csv

pi, G = math.pi, c.G


def csv(name, head, rows):
    write_csv(f"diagrams/data/ch45-{name}.csv", head, rows)


def sa(acc, dt, T, z=0.05):
    u, _ = m.sdof_fast(acc, dt, 2 * pi / T, z)
    return float(np.max(np.abs(u))) * (2 * pi / T) ** 2 / G


def main():
    t, a, dt = c.motion()
    T = np.logspace(math.log10(0.02), math.log10(3), 105)
    band = np.array([[sa(c.motion(None, 9000 + i)[1], dt, x) for x in T] for i in range(100)])
    q = np.percentile(band, [16, 50, 84], axis=0)
    csv("band", ["T", "rec", "lo", "mid", "hi"], [[T[i], sa(a, dt, T[i]), *q[:, i]] for i in range(len(T))])
    csv("uhs", ["T", "sa"], [[0.02, .42], [0.1, .62], [0.2, .83], [0.5, .57], [1, .31], [2, .12]])
    csv("zeta", ["T", "z2", "z5", "z10"], [[x, *[sa(a, dt, x, z) for z in (.02, .05, .10)]] for x in T])
    # three pendulums of different period under one record
    w = [2 * pi / x for x in (0.2, 0.5, 1.0)]
    U = [m.sdof_fast(a, dt, x, .05)[0] * x * x / G for x in w]
    csv("three", ["t", "a", "u1", "u2", "u3"], [[t[i], a[i] / G, *[u[i] for u in U]] for i in range(0, 2401, 4)])
    # two kicks
    h = lambda x: np.where(x > 0, np.exp(-.05 * 10 * np.maximum(x, 0)) * np.sin(10 * np.maximum(x, 0)), 0.0)
    x = np.linspace(0, 3, 401)
    csv("kicks", ["t", "a", "b", "s"], [[x[i], h(x)[i], 0.7 * h(x - .5)[i], h(x)[i] + .7 * h(x - .5)[i]] for i in range(401)])
    csv("rho", ["r", "z2", "z5", "z10"], [[r, *[m.cqc_rho(0, z, z, 1.0, r) for z in (.02, .05, .10)]] for r in np.linspace(1, 2, 101)])
    a0, a1 = m.rayleigh(2 * pi * 3, 2 * pi * 12, .05, .05)
    csv("rayleigh", ["f", "m", "k", "z"], [[f, 100 * a0 / (4 * pi * f), 100 * a1 * pi * f, 100 * m.rayleigh_zeta(a0, a1, 2 * pi * f)] for f in np.linspace(1, 25, 121)])
    th = np.linspace(0, 2 * pi, 121)
    csv("loop", ["u", "f", "e"], [[math.cos(y), math.cos(y) - .25 * math.sin(y), math.cos(y)] for y in th])
    # broadened floor spectrum, quarter-g ground
    _, b, _ = s.ground()
    F = np.logspace(0, math.log10(30), 140)
    fl = [s.floors(b, dt, x)[2] for x in (.85, .925, 1.0, 1.075, 1.15)]
    B = np.array([[s.peak(y, dt, f) for f in F] for y in fl])
    csv("broad", ["f", "plain", "env"], [[F[i], B[2, i], B[:, i].max()] for i in range(len(F))])
    f3 = s.floors(b, dt)
    csv("floors", ["f", "g", "f1", "f2", "f3"], [[f, s.peak(b, dt, f), *[s.peak(y, dt, f) for y in f3]] for f in F])
    csv("half", ["f", "t"], [[f, m.transmissibility(f / 8.0, .03)] for f in np.linspace(6.5, 9.5, 151)])
    # design point: load total and resistance densities
    N = NormalDist
    csv("rel", ["x", "s", "r"], [[y, 100 * N(190, 23.065).pdf(y), 100 * N(304.629, 30.463).pdf(y)] for y in np.linspace(80, 420, 171)])
    P = N().cdf
    csv("hclpf", ["a", "mid", "hi"], [[y, P(math.log(y / 1.9) / .25), P(math.log(y / (1.9 * math.exp(-1.6449 * .30))) / .25)] for y in np.linspace(.3, 3.2, 146)])
    # yielding oscillator: displacement ratio against period for R = 4 (100 records would be needed for a rule)
    D = c.R("ductility")
    rows = []
    for x in np.logspace(math.log10(.08), math.log10(1.5), 24):
        w0 = 2 * pi / x
        el = float(np.max(np.abs(m.sdof_fast(a, dt, w0, .05)[0])))
        rows.append([x] + [ductility_ratio(a, dt, w0, el, r) for r in (2.0, 4.0)])
    csv("duct", ["T", "r2", "r4"], rows)


def ductility_ratio(a, dt, w0, el, R):
    out = m.ep_peak(a, dt, w0, .05, w0 * w0 * el / R)
    u = out[0] if isinstance(out, tuple) else out
    return u / el


if __name__ == "__main__":
    main()
    print("figure data written")
