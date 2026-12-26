"""Chapter 7, v5: the numbers and plot data behind the pictures that were
drawn for the rewrite: the neutron account of the paper core (first and last
page), the crowd alive at one moment, the random-walk cloud, k against slab
thickness, three coarse cells against the exact curve, the fission source
generation by generation, power iteration with and without a Wielandt shift,
the flat optimum of the least-volume cylinder, and the face coefficient of
two materials."""
from __future__ import annotations

import math

import numpy as np

from common import (data, graphite_hrr, lamarsh_example, lamarsh_u_graphite,
                    model, moderator)
import fd_order
import lesson_c_numbers
import lesson_h_hrr
import lesson_i_threecell
from homayoun.report import Report, write_csv

SEED = 7
WALKERS = 260
STEPS = (25, 100, 400)
RATE_WALKERS = 20000
V0 = 2.2e5                       # cm/s
PHI_CORE = 3                     # place of the core-average thermal flux


# [start: account]
def account():
    """Out of every 100 neutrons born in the paper core: where do they end?"""
    s = lesson_h_hrr.solve()
    c = s["c"]
    out = {}
    for name, b2 in (("bare", s["b2_bare"]), ("8 cm", s["b2_8"])):
        one = 1 - 1 / (1 + c["M2"] * b2)          # modified one-group
        fast = 1 - 1 / (1 + c["L1"] * b2)         # leaves while slowing down
        slow = (1 - fast) * (1 - 1 / (1 + c["L2"] * b2))
        out[name] = dict(leak=one, fast=fast, slow=slow)
    return out
# [end: account]


def crowd():
    """Thermal neutrons in the core at one moment, and how fast they turn over."""
    r = data.reg("hrr.fuel_trap_radius_cm")
    h = data.reg("hrr.active_height") / 10
    vol = math.pi * r * r * h
    phi = data.reg("hrr_anl.flux_leu_bol")[PHI_CORE]
    vbar = V0 / model.maxwell_factor()
    n = phi / vbar
    born = lesson_c_numbers.continuity()["born"]
    mev = data.constant("m_n_c2_MeV")                 # rest energy of a neutron
    grams = mev * 1.602176634e-13 / data.constant("c_m_per_s") ** 2 * 1e3
    total = n * vol
    sa2 = data.reg("hrr_xs2g.fuel_leu_bu0")[3]         # cell, thermal group
    return dict(vol=vol, phi=phi, n=n, total=total, gram=total * grams,
                born=born, life=total / born, thermal=1 / (vbar * sa2))


# [start: walk]
def walk(n, steps, rng):
    """n walkers, free path 1, isotropic turns; positions after `steps`."""
    pos = np.zeros((n, 3))
    for _ in range(steps):
        mu = rng.uniform(-1, 1, n)
        om = rng.uniform(0, 2 * math.pi, n)
        s = rng.exponential(1.0, n)
        side = np.sqrt(1 - mu * mu)
        pos += s[:, None] * np.c_[side * np.cos(om), side * np.sin(om), mu]
    return pos
# [end: walk]


def main():
    r = Report()
    r.line("Where do 100 neutrons end? (modified one-group; split by the")
    r.line("product form: first slowing down with L1^2, then L2^2)")
    r.table(["core", "leave", "fast", "slow"],
            [[k, 100 * v["leak"], 100 * v["fast"], 100 * v["slow"]]
             for k, v in account().items()], ["s", ".1f", ".1f", ".2f"])
    r.line()
    c = crowd()
    r.line("The thermal crowd in the core at one moment (10 MW)")
    r.kv("core volume", c["vol"] / 1000, ".1f", "L")
    r.kv("mean thermal flux (ANL)", c["phi"], ".4e", "1/(cm2 s)")
    r.kv("density phi/vbar", c["n"], ".3e", "1/cm3")
    r.kv("thermal neutrons in the core", c["total"], ".3e")
    r.kv("their mass", c["gram"], ".2e", "g")
    r.kv("neutrons born per second", c["born"], ".4g", "1/s")
    r.kv("crowd / births per second", c["life"], ".2e", "s")
    r.kv("1/(vbar Sa2), one thermal neutron", c["thermal"], ".2e", "s")
    r.line()

    rng = np.random.default_rng(SEED)
    rows = []
    clouds = {}
    for m in STEPS:
        p = walk(RATE_WALKERS, m, rng)
        r2 = np.sum(p * p, axis=1)
        rows.append([m, math.sqrt(r2.mean()), math.sqrt(2 * m)])
        clouds[m] = p[:WALKERS, :2]
    r.line(f"Random walk, free path 1, {RATE_WALKERS} walkers, seed {SEED}")
    r.table(["steps", "rms r", "sqrt(2N)"], rows, ["d", ".2f", ".2f"])
    write_csv("diagrams/data/ch07-walk.csv",
              [f"{a}{m}" for m in STEPS for a in "xy"],
              [[float(clouds[m][i, j]) for m in STEPS for j in (0, 1)]
               for i in range(WALKERS)])
    r.line()

    mix = lamarsh_u_graphite(lamarsh_example("ex6_8")["rho_U235"])
    kinf = mix["nusf"] / mix["sa"]
    rows = [[a, kinf / (1 + mix["L2"] * (math.pi / a) ** 2),
             1 / (1 + mix["L2"] * (math.pi / a) ** 2)]
            for a in np.linspace(50, 1200, 116)]
    write_csv("diagrams/data/ch07-k-size.csv", ["a", "k", "stay"],
              [[float(x) for x in q] for q in rows])

    t = lesson_i_threecell.solve(3)
    u = t["s"] / t["sa"]
    w = moderator("H2O")
    x = np.linspace(0, 15, 76)
    ex = fd_order.exact(x, t["s"], w["D_cm"], t["sa"], 15.0, "marshak")
    write_csv("diagrams/data/ch07-threecell.csv", ["x", "exact"],
              [[float(a), float(b / u)] for a, b in zip(x, ex)])
    r.line("Three coarse cells: phi/(S/Sa) at 2.5, 7.5, 12.5 cm")
    r.line("  " + "  ".join(f"{v / u:.4f}" for v in t["x"]))
    r.line()

    # source shape, 300 cm bare slab, all births in the left tenth
    mat = {"D": mix["D"], "sa": mix["sa"], "nusf": mix["nusf"]}
    mesh = model.Mesh("slab", [(300.0, 150, mat)])
    phi0 = np.where(mesh.x < 30.0, 1.0, 1e-9)
    keep = {}
    for it in (1, 2, 4, 8, 40):
        res = model.power_iteration(mesh, "zero", "zero", tol_k=0.0, tol_s=0.0,
                                    max_it=it, phi0=phi0)
        keep[it] = res["phi"] / res["phi"].sum() * mesh.n
        r.kv(f"k after generation {it}", res["k_hist"][-1], ".4f")
    write_csv("diagrams/data/ch07-generations.csv",
              ["x"] + [f"g{i}" for i in keep],
              [[float(mesh.x[j])] + [float(keep[i][j]) for i in keep]
               for j in range(mesh.n)])
    r.line()

    half = 1200.0
    mesh = model.Mesh("slab", [(half, 400, mat)])
    k1 = model.slab_mode_k(mix["nusf"], mix["sa"], mix["D"], 2 * half, 1)
    runs = {}
    for name, sh in (("none", None), ("k1+0.2", k1 + 0.2), ("k1+0.02", k1 + 0.02)):
        runs[name] = model.power_iteration(mesh, "reflect", "zero", tol_k=1.0,
                                           tol_s=1e-6, shift=sh)
        r.kv(f"iterations, shift {name}", runs[name]["it"], "d")
    n = max(v["it"] for v in runs.values())
    write_csv("diagrams/data/ch07-shift.csv", ["it", "none", "s02", "s002"],
              [[i + 1] + [float(v["err_hist"][i]) if i < v["it"] else float("nan")
                          for v in runs.values()] for i in range(n)])
    r.line()

    best = model.min_volume_cylinder(1.0)
    rb, hb = best[0], best[1]
    v0 = math.pi * rb * rb * hb
    rows = []
    for q in np.linspace(0.4, 2.6, 89):               # H / (2 R)
        hr = 2 * q
        rad = math.sqrt(2.405 ** 2 + (math.pi / hr) ** 2)
        rows.append([float(q), float(math.pi * rad ** 3 * hr / v0)])
    write_csv("diagrams/data/ch07-minvol.csv", ["q", "v"], rows)
    r.kv("best H/(2R)", hb / (2 * rb), ".3f")

    g = graphite_hrr()
    dg = g["D"] if isinstance(g, dict) else g[0]
    dw = w["D_cm"]
    har, ari = 2 * dw * dg / (dw + dg), (dw + dg) / 2
    r.line()
    r.line("Face between a water cell and a graphite cell of equal width")
    r.kv("series (harmonic) D", har, ".4f", "cm")
    r.kv("plain average D", ari, ".4f", "cm")
    r.kv("plain / series", ari / har, ".2f")
    r.save("companion/ch07/expected/lesson_pictures.txt")


if __name__ == "__main__":
    main()
