"""How long does the power take? Arrival times against time constants.

Every number here answers a question of a reader who holds a time constant
for a time of arrival:
  * power of the 0.10 $ step from 10 MW after 1, 2, 3 1/3 and 5 minutes;
  * the same kind of table for the fuel and water temperatures alone, after a
    step of the power (no reactivity feedback);
  * the five time constants of the chapter, each with its own definition;
  * why the hand model is near the full model at 10 MW: two errors, opposite;
  * one point of the Bode diagram by hand;
  * the axial weight of the fuel temperature (chopped cosine).
"""
from __future__ import annotations

import cmath
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import l_poles
import we2_step
from common import data, feedback, kin, model, thermal
from homayoun.report import Report
from l_figures import slow_opts


def power_table(rep):
    k, th, fb = kin(), thermal(), feedback()
    rho = 0.10 * k.beta
    r = model.simulate(k, th, fb, 10e6, 600.0, rho_ext=model.step(rho), **slow_opts())
    aP = model.power_defect(10e6, th, fb) / 10
    Pf = 10 - rho / aP
    rep.line("0.10 $ step from 10 MW: how much of the rise is still missing")
    rep.kv("final power", Pf, ".3f", "MW")
    rows = []
    for t in (60.0, 120.0, 200.0, 300.0):
        P = r.at("P", t) / 1e6
        rows.append([t, P, 100 * (Pf - P) / (Pf - 10)])
    rep.table(["t s", "P MW", "missing %"], rows, [".0f", ".2f", ".1f"])
    t = np.linspace(1, 600, 59901)
    gap = np.array([Pf - r.at("P", x) / 1e6 for x in t])
    rep.kv("missing part falls to 5 % at", float(t[np.argmax(gap < 0.05 * (Pf - 10))]), ".0f", "s")
    rep.line()


def temperature_table(rep):
    """Both nodes after a step of the power; steady water inlet."""
    th = thermal()
    K = 2 * th.Wcp
    A = np.array([[-th.hA / th.Cf, th.hA / th.Cf],
                  [th.hA / th.Cc, -(th.hA + K) / th.Cc]])
    b = 1e6 * np.array([(1 - th.fd) / th.Cf, th.fd / th.Cc])
    end = -np.linalg.solve(A, b)
    s = solve_ivp(lambda t, y: A @ y + b, (0, 2), [0, 0], rtol=1e-10, atol=1e-12,
                  dense_output=True)
    rep.line("Fuel and water after a step of 1 MW in the power (two nodes)")
    rep.line("d(dT_f)/dt, d(dT_c)/dt = A (dT_f, dT_c) + b, K, s, MW")
    for i, name in enumerate(("fuel", "water")):
        rep.line(f"  {name:6s} {A[i, 0]:8.2f} {A[i, 1]:8.2f}   + {b[i]:6.3f} K/s per MW")
    rep.kv("final rise, fuel and water", f"{end[0]:.3f}, {end[1]:.3f} K")
    f = lambda t: s.sol(t) / end                                     # noqa: E731
    rep.table(["t s", "fuel, share", "water, share"],
              [[t, *f(t)] for t in (0.084, 0.25, 0.50, 1.00)], [".3f", ".2f", ".2f"])
    for q in (1 - math.exp(-1), 0.95):
        tt = [brentq(lambda t: f(t)[i] - q, 1e-6, 2) for i in (0, 1)]
        rep.kv(f"time to {100 * q:.0f} %, fuel, water", f"{tt[0]:.2f}, {tt[1]:.2f} s")
    rep.line()


def five_constants(rep):
    rows = we2_step.solve()[3]
    lam1, C, K, alpha, pol = l_poles.solve()
    slow = [r for r in pol if r["P"] == 10.0][0]
    two = [r for r in rows if r["nodes"] == 2 and abs(r["rd"] - 0.10) < 1e-9][0]
    k, th, fb = kin(), thermal(), feedback()
    aP = model.power_defect(10e6, th, fb) / 10
    a, beta = -aP * 10, k.beta
    x = 0.10 * beta
    nf = 1 + x / a                       # tau = (beta + a n_f)/(lambda a n_f)
    rep.line("Five time constants of one core at 10 MW, s")
    rep.kv("hand, two nodes, 0.10 $ step", (beta + a * nf) / (lam1 * a * nf), ".1f")
    rep.kv("full solution, gap / e after 1 s", two["tau"], ".1f")
    rep.kv("hand, two nodes, very small step", (beta + a) / (lam1 * a), ".1f")
    rep.kv("hand, one node, very small step", -1 / slow["r1"].real, ".1f")
    rep.kv("slowest pole of the full model", -1 / slow["s2"].real, ".1f")
    rep.line()


def two_errors(rep):
    k, fb = kin(), feedback()
    lam1 = k.beta / sum(b / l for b, l in zip(k.beta_i, k.lam))
    k1 = model.make_kin([k.beta], [lam1], k.Lam)
    th2 = thermal(nodes=2)

    def pole_one_group(P0):
        g = lambda s: 1 - complex(model.G0(s, k1)) * complex(        # noqa: E731
            model.H_feedback(s, th2, fb, P0))
        f = lambda s: g(s).real                                      # noqa: E731
        return brentq(f, -0.0791, -1e-9)
    hand = {r["P"]: r for r in l_poles.solve()[-1]}
    rep.line("Slowest pole, 1/s: which error does the hand model make?")
    rows = []
    for P in (0.01, 1.0, 10.0):
        h, full = hand[P]["r1"].real, hand[P]["s2"].real
        one = pole_one_group(P * 1e6)
        rows.append([P, h, one, full, 100 * (one / full - 1), 100 * (h / one - 1),
                     100 * (h / full - 1)])
    rep.table(["P MW", "1 node 1 gr", "2 nodes 1 gr", "full", "group %", "node %", "both %"],
              rows, ["g", ".4g", ".4g", ".4g", "+.0f", "+.0f", "+.0f"])
    rep.line("group %: one delayed group instead of six; node %: one node instead")
    rep.line("of two; both %: hand model against the full model")
    rep.line()


def bode_point(rep):
    k = kin()
    lam1 = k.beta / sum(b / l for b, l in zip(k.beta_i, k.lam))
    w = 2 * math.pi * 0.01
    g1 = (1j * w + lam1) / (1j * w)
    g6 = complex(model.G0(1j * w, k)) * k.beta
    rep.line("One point of the Bode diagram by hand, f = 0.01 Hz, beta G0")
    rep.kv("omega, and sqrt(omega^2 + lambda^2)", f"{w:.4f}, {math.hypot(w, lam1):.4f} rad/s")
    for name, g in (("one group", g1), ("six groups", g6)):
        rep.kv(f"{name}: size, angle", f"{abs(g):.2f}, {math.degrees(cmath.phase(g)):.1f} deg")
    rep.line()


def axial_weight(rep):
    """Chopped cosine with the benchmark's axial peak-to-average ratio; weight
    of a place in the Doppler feedback taken as flux times importance ~ p^2."""
    pk = float(data.reg("hrr.hcf_axial"))
    x = brentq(lambda v: v / math.sin(v) - pk, 0.1, math.pi / 2)
    z = np.linspace(-1, 1, 20001)
    p = np.cos(x * z)
    p /= np.trapezoid(p, z) / 2
    F = np.trapezoid(p ** 3, z) / np.trapezoid(p ** 2, z)
    th, fb = thermal(), feedback()
    film = fb.af * (1 - th.fd) / th.hA * 1e11                        # pcm/MW
    bulk = (fb.af + fb.ac) / (2 * th.Wcp) * 1e11
    ten = 0.10 * kin().beta * 1e5
    rep.line("Axial shape: hot places weigh more (weight flux x importance)")
    rep.kv("axial peak over average", pk, ".2f")
    rep.kv("weighted over plain mean", F, ".2f")
    rep.kv("alpha_P: fuel over water, with water", f"{film:.2f}, {bulk:.2f} pcm/MW")
    rows = [["plain mean", film + bulk], ["axial weight", F * film + bulk]]
    for fr in (1.05, 1.10):
        rows.append([f"axial x assumed radial {fr:.2f}", fr * (F * film + bulk)])
    rep.table(["weight", "alpha_P pcm/MW", "larger %", "final power MW"],
              [[n, a, 100 * (a / (film + bulk) - 1), 10 - ten / a] for n, a in rows],
              ["s", ".2f", ".0f", ".2f"])


def main():
    rep = Report()
    power_table(rep)
    temperature_table(rep)
    five_constants(rep)
    two_errors(rep)
    bode_point(rep)
    axial_weight(rep)
    rep.save("companion/ch13/expected/l_arrival.txt")


if __name__ == "__main__":
    main()
