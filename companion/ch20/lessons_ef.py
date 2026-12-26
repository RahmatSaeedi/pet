"""Chapter 20, lesson groups e and f: parallel-channel split, velocity vs
gap, the network iteration by hand, bypass leakage and its change with flow.

    python companion/ch20/lessons_ef.py
"""
from __future__ import annotations

import common as c
from common import model as m
from homayoun.report import Report, write_csv

OUT = "companion/ch20/expected/"


def split():
    r = Report()
    r.line("Lesson e-split: two paths sharing one dp, R2 = 2 R1, Q = 1")
    for n, lab in ((1.0, "laminar n = 1"), (1.75, "Blasius n = 1.75"),
                   (2.0, "quadratic n = 2")):
        q, dp = m.split_power_law([1.0, 2.0], 1.0, n)
        r.kv(f"  {lab}: Q1, Q2, dp/R1", f"{q[0]:.4f} {q[1]:.4f} {dp:.4f}")
    r.save(OUT + "l_split.txt")
    r = Report()
    r.line("Lesson e-gap: velocity ratio for a gap 10 % smaller, v ~ g^m")
    for b, lab in ((1.0, "laminar b = 1"), (0.25, "Blasius b = 1/4"),
                   (0.0, "rough b = 0")):
        mm = m.gap_exponent(b)
        r.kv(f"  {lab}: m, 0.9^m", f"{mm:.4f} {0.9**mm:.4f}")
    r.save(OUT + "l_gap.txt")
    # figure: velocity ratio vs gap, friction-only and network
    base = c.core()
    w = base["w"]
    nom = base["std"].channels[0]
    rows = []
    for k in range(0, 41):
        g = (1.7 + 0.025 * k) * 1e-3
        hot = m.Channel("h", c.WIDTH, g, c.L_CH, k_in=nom.k_in, k_out=nom.k_out)
        v = hot.velocity(base["dpc_std"], w["rho"], w["mu"])
        v0 = nom.velocity(base["dpc_std"], w["rho"], w["mu"])
        fr = (m.slot_dh(c.WIDTH, g) / nom.dh) ** m.gap_exponent(0.25)
        rows.append([g * 1e3, v / v0, fr, (g / c.GAP) ** 2])
    write_csv("diagrams/data/ch20-gapvel.csv", ["g", "net", "fric", "lam"], rows)


def network_hand():
    """Two-path toy for the hand iteration of lesson e-network: path A one
    standard element (as in WE 20-2), path B the trap orifice; Q = A + B
    fixed. Bisection on dp, three steps printed."""
    base = c.core()
    w = base["w"]
    rho, mu = w["rho"], w["mu"]
    std1 = m.Path("std", base["std"].channels, a_fit=base["a_noz"],
                  k_fit=base["k_fit"], n=1)
    trap = c.bypass_paths()[0]
    q_tot = 40.0 / 3600.0
    r = Report()
    r.line("Lesson e-network: bisection by hand, one element + trap, 40 m3/h")
    lo, hi = 0.0, 40.0e3
    for k in range(1, 7):
        mid = 0.5 * (lo + hi)
        qa, qb = std1.flow(mid, rho, mu), trap.flow(mid, rho, mu)
        s = (qa + qb) * 3600
        r.line(f"  step {k}: dp {mid/1e3:7.3f} kPa  Q_A {qa*3600:7.3f}  "
               f"Q_B {qb*3600:6.3f}  sum {s:7.3f}")
        if qa + qb < q_tot:
            lo = mid
        else:
            hi = mid
    dp, fl, it = m.solve_network([std1, trap], q_tot, rho, mu)
    r.kv("converged dp (kPa)", dp / 1e3, ".4f")
    r.kv("Q_A, Q_B (m3/h)", f"{fl[0]*3600:.4f} {fl[1]*3600:.4f}")
    r.kv("steps to 1e-12", it, "d")
    r.save(OUT + "l_network.txt")


def bypass():
    b = c.ch20("bypass")
    base = c.core()
    w = base["w"]
    rho, mu = w["rho"], w["mu"]
    r = Report()
    r.line("Lesson f-paths: one leakage annulus and the orifices at the core dp")
    dp = base["dp"]
    wl = 3.141592653589793 * b["leak_od_mm"] * c.MM
    g = b["leak_clearance_mm"] * c.MM
    L = b["leak_L_mm"] * c.MM
    q_pure = m.slot_laminar_flow(dp, wl, g, L, mu)
    v_pure = q_pure / (wl * g)
    leak = c.bypass_paths()[2]
    q_l = leak.flow(dp, rho, mu) / (c.N_STD + c.N_CTL)
    v_l = q_l / (wl * g)
    r.kv("core dp (kPa)", dp / 1e3, ".3f")
    r.kv("annulus width pi D (mm), gap (mm)", f"{wl*1e3:.1f}  {g*1e3:.2f}")
    r.kv("pure laminar slot Q (m3/h)", q_pure * 3600, ".4f")
    r.kv("  velocity, Re", f"{v_pure:.3f}  {m.reynolds(rho, v_pure, 2*g, mu):.0f}")
    r.kv("with entry/exit K 1.5 (m3/h)", q_l * 3600, ".4f")
    r.kv("  velocity, Re", f"{v_l:.3f}  {m.reynolds(rho, v_l, 2*g, mu):.0f}")
    r.kv("25 annuli (m3/h)", 25 * q_l * 3600, ".3f")
    tr, ho = c.bypass_paths()[:2]
    r.kv("trap orifice K = 1/mu^2", tr.k, ".4f")
    r.kv("trap orifice velocity (m/s)", (2 * dp / (rho * tr.k)) ** 0.5, ".3f")
    r.kv("trap orifice Q (m3/h)", tr.flow(dp, rho) * 3600, ".3f")
    r.kv("8 holes Q (m3/h)", ho.flow(dp, rho) * 3600, ".3f")
    r.save(OUT + "l_bypass.txt")
    r = Report()
    r.line("Lesson f-effect: bypass share vs total flow (same network)")
    rows = []
    paths = base["paths"]
    for frac in (1.0, 0.5, 0.2, 0.1, 0.05, 0.02):
        q = base["q_tot"] * frac
        dpx, fl, _ = m.solve_network(paths, q, rho, mu)
        share = sum(fl[2:]) / q
        leak_s = fl[4] / q
        rows.append([frac, dpx / 1e3, share, leak_s])
    r.table(["flow", "dp kPa", "bypass", "leak"], rows,
            [".2f", ".4f", ".4f", ".5f"])
    gs = []
    for gm in (0.05, 0.10, 0.15, 0.20):
        ch = m.Channel("l", wl, gm * c.MM, L, n=25, k_extra=b["leak_K"])
        gs.append([gm, ch.flow(dp, rho, mu) * 3600])
    r.line()
    r.table(["gap mm", "25 leaks m3/h"], gs, [".2f", ".3f"])
    r.save(OUT + "l_bypass_flow.txt")


if __name__ == "__main__":
    split()
    network_hand()
    bypass()
