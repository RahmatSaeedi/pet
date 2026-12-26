"""WE 16-9 (A): a two-node analytic nodal solution by hand.

One-group reflected slab of Chapter 11 (A-204): fuel half-width 20 cm
(symmetry at the centre) and 25 cm of water with zero flux at the outer
face, both in Chapter 11's modified one-group constants. Node 1 = all the
fuel, node 2 = all the water. The hand procedure (half-node relations,
continuity, node balances, secant on k) is printed step by step and checked
against the general nodal solver, the analytic critical condition and FD.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from common import load, model, reg
from homayoun.report import Report


def materials():
    m11 = load(11, "model")
    s11 = load(11, "slabs")
    f = m11.collapse_one_group(s11.fuel_2g())
    w = m11.collapse_one_group(s11.water_2g())
    a = load(11, "common").R("ch11.slab_core_half_cm")
    t = load(11, "common").R("ch11.slab_reflector_cm")
    return (f.D[0], f.sa[0], f.nsf[0]), (w.D[0], w.sa[0]), a, t


# [start: solve]
def g_fuel(D, sa, nsf, k, h):
    B = math.sqrt((nsf / k - sa) / D)          # buckling of the fuel node
    th = B * h / 2
    return B * th / math.sin(th) ** 2, B / math.tan(th), B, th


def g_water(D, sa, h):
    kap = math.sqrt(sa / D)                    # hyperbolic mode, B = i kappa
    y = kap * h / 2
    return kap * y / math.sinh(y) ** 2, kap / math.tanh(y), kap, y


def residual(k, fuel, water, h1, h2):
    """Node-1 balance residual with phibar_1 = 1 (1/cm)."""
    D1, sa1, nsf = fuel
    D2, sa2 = water
    ga1, gb1, _, _ = g_fuel(D1, sa1, nsf, k, h1)
    ga2, gb2, _, _ = g_water(D2, sa2, h2)
    c2 = D2 * gb2 / (2 * D2 * ga2 + sa2 * h2)  # phibar_2 = c2 phi_s
    phis = D1 * ga1 / (D1 * gb1 + D2 * gb2 - D2 * ga2 * c2)
    return D1 * (ga1 - gb1 * phis) / h1 + sa1 - nsf / k, phis, c2 * phis
# [end: solve]


def analytic_k(fuel, water, a, t):
    D1, sa1, nsf = fuel
    D2, sa2 = water
    kap = math.sqrt(sa2 / D2)

    def f(k):
        B = math.sqrt((nsf / k - sa1) / D1)
        return D1 * B * math.tan(B * a) - D2 * kap / math.tanh(kap * t)
    kinf = nsf / sa1
    hi = kinf * (1 - 1e-12)
    lo = nsf / (sa1 + D1 * (math.pi / (2 * a)) ** 2) * (1 + 1e-9)
    return brentq(f, lo, hi, xtol=1e-14)


def fd_k(fuel, water, a, t, h):
    D1, sa1, nsf = fuel
    D2, sa2 = water
    n1, n2 = int(round(a / h)), int(round(t / h))
    D = np.array([D1] * n1 + [D2] * n2)
    sa = np.array([sa1] * n1 + [sa2] * n2)
    nf = np.array([nsf] * n1 + [0.0] * n2)
    n = n1 + n2
    A = np.diag(sa * h)
    for i in range(n - 1):
        c = 1 / (h / (2 * D[i]) + h / (2 * D[i + 1]))
        A[i:i + 2, i:i + 2] += [[c, -c], [-c, c]]
    A[-1, -1] += 2 * D[-1] / h
    w = np.linalg.eigvals(np.linalg.solve(A, np.diag(nf * h)))
    return float(np.max(w.real))


def main():
    fuel, water, a, t = materials()
    r = Report()
    r.line("WE 16-9: two-node nodal solution of a reflected one-group slab")
    r.kv("fuel D, Sigma_a, nuSigma_f", f"{fuel[0]:.4f}, {fuel[1]:.6f}, {fuel[2]:.6f}")
    r.kv("  more digits", f"{fuel[0]:.7f}, {fuel[1]:.8f}, {fuel[2]:.8f}")
    r.kv("water D, Sigma_a", f"{water[0]:.4f}, {water[1]:.6f}")
    r.kv("  more digits", f"{water[0]:.7f}, {water[1]:.8f}")
    r.kv("fuel half-width, water", f"{a:.1f}, {t:.1f} cm")
    ga2, gb2, kap, y = g_water(water[0], water[1], t)
    r.kv("water: kappa, y = kappa h/2", f"{kap:.6f} 1/cm, {y:.5f}")
    r.kv("water: g_a, g_b", f"{ga2:.6e}, {gb2:.6e} 1/cm")
    r.line()
    rows = []
    for kg in (1.30, 1.35):
        ga1, gb1, B, th = g_fuel(*fuel, kg, a)
        res, phis, pb2 = residual(kg, fuel, water, a, t)
        rows.append([kg, B, th, ga1, gb1, phis, pb2, res])
    # secant from the two guesses
    k0, k1 = rows[0][0], rows[1][0]
    r0, r1 = rows[0][7], rows[1][7]
    sec = []
    for _ in range(4):
        k2 = k1 - r1 * (k1 - k0) / (r1 - r0)
        k0, r0 = k1, r1
        k1, r1 = k2, residual(k2, fuel, water, a, t)[0]
        sec.append([k1, r1])
    r.table(["k guess", "B", "theta", "g_a", "g_b", "phi_s", "phibar2", "R(k)"], rows,
            [".2f", ".5f", ".4f", ".5f", ".5f", ".4f", ".4f", "+.3e"])
    r.table(["secant k", "R(k)"], sec, [".8f", "+.2e"])
    kn = sec[-1][0]
    nodes = [model.Node(a, np.array([fuel[0]]), np.array([[fuel[1]]]), np.array([[fuel[2]]])),
             model.Node(t, np.array([water[0]]), np.array([[water[1]]]), np.array([[0.0]]))]
    kg = model.nodal_solve(nodes)["k"]
    ka = analytic_k(fuel, water, a, t)
    r.line()
    r.kv("k two-node (hand procedure)", kn, ".8f")
    r.kv("k nodal solver (2 nodes)", kg, ".8f")
    r.kv("k analytic (tan = coth condition)", ka, ".8f")
    fr = (round(fuel[0], 4), round(fuel[1], 6), round(fuel[2], 6))
    wr = (round(water[0], 4), round(water[1], 6))
    r.kv("k analytic, constants rounded as printed", analytic_k(fr, wr, a, t), ".7f")
    rows = [[h, fd_k(fuel, water, a, t, h), (fd_k(fuel, water, a, t, h) - ka) / ka * 1e5]
            for h in (5.0, 2.5, 1.25, 0.25)]
    r.table(["FD h cm", "k FD", "dk/k 1e-5"], rows, [".2f", ".8f", "+.1f"])
    _, phis, pb2 = residual(kn, fuel, water, a, t)
    r.kv("phi_s / phibar_1, phibar_2 / phibar_1", f"{phis:.5f}, {pb2:.5f}")
    k0 = analytic_k(fuel, water, a, t)
    rows = []
    for name, i, which in (("fuel D", 0, "f"), ("fuel Sigma_a", 1, "f"),
                           ("water D", 0, "w"), ("water Sigma_a", 1, "w")):
        f2, w2 = list(fuel), list(water)
        (f2 if which == "f" else w2)[i] *= 1.10
        k2 = analytic_k(tuple(f2), tuple(w2), a, t)
        rows.append([name + " +10 %", k2, (k2 - k0) / k0 * 1e5])
    r.table(["input changed", "k analytic", "dk/k pcm"], rows, ["s", ".6f", "+.0f"])
    r.save("companion/ch16/expected/we9_twonode.txt")


if __name__ == "__main__":
    main()
