"""Lesson sec-ch30-d-summing: true coincidence summing, random summing and
dead time of the pulse processor.

    python companion/ch30/l_d_summing.py
"""
import math

import calib as k
import common as c
import model as m
from common import Report


def et(e: float, close: float = 1.0) -> float:
    """Total efficiency = eps_p / (P/T), times the closeness factor."""
    h = k.hp()
    pt = m.peak_to_total(e, h["pt_floor"], h["pt_amp"], h["pt_scale_keV"])
    return close * k.eps_true(e) / pt


def main() -> None:
    rep = Report()
    h = k.hp()
    rep.line("Peak-to-total and total efficiency at the teaching distance")
    rows = []
    for e in (511.0, 1173.228, 1332.492):
        pt = m.peak_to_total(e, h["pt_floor"], h["pt_amp"], h["pt_scale_keV"])
        rows.append([e, k.eps_true(e), pt, et(e)])
    rep.table(["E keV", "eps_p", "P/T", "eps_t"], rows,
              [".1f", ".5f", ".4f", ".5f"])
    rep.line()
    rep.line("Co-60 cascade 1173.2 -> 1332.5 keV: survival C = 1 - p eps_t")
    rows = []
    for f in (1.0, 2.0, 4.0, h["close_factor"]):
        c1 = m.sum_loss_factor(et(1332.492, f), 0.9998)
        c2 = m.sum_loss_factor(et(1173.228, f), 0.9985)
        rows.append([f, c1, c2, (1 - c1) * 100, (1 - c2) * 100])
    rep.table(["closeness", "C(1173)", "C(1332)", "loss1173 %", "loss1332 %"],
              rows, [".0f", ".4f", ".4f", ".2f", ".2f"])
    rep.line()
    rep.line("Sum peak of Co-60 at 2505.7 keV per decay, closeness 1 and 8")
    for f in (1.0, h["close_factor"]):
        s = f * k.eps_true(1173.228) * f * k.eps_true(1332.492)
        rep.kv(f"A eps_p1 eps_p2 / A at x{f:.0f}", s, ".3e")
        rep.kv("ratio sum peak / 1332 peak", s / (f * k.eps_true(1332.492)), ".4f")
    rep.line()
    ann = c.annihilation("F-18")
    rep.line("F-18: 511 keV pair (independent-detection upper bound)")
    rep.kv("511 keV photons per decay", ann, ".4f")
    for f in (1.0, h["close_factor"]):
        e = et(511.0, f)
        rep.kv(f"eps_t(511) x{f:.0f}", e, ".4f")
        rep.kv("C(511) = 1 - eps_t", m.sum_loss_factor(e, 1.0), ".4f")
    rep.line()
    tau = h["pulse_dead_us"] * 1e-6
    rep.line("Dead time and random summing, tau = 8 us per pulse")
    rows = []
    for n in (1e3, 5e3, 2e4, 5e4):
        mm = n / (1 + n * tau)
        live = 1 / (1 + n * tau)
        rs = 1 - math.exp(-2 * n * tau)
        rows.append([n, mm, live, (1 - live) * 100, rs * 100])
    rep.table(["n true cps", "m cps", "live frac", "dead %", "pile-up %"],
              rows, [".0f", ".0f", ".4f", ".2f", ".2f"])
    rep.line()
    n = 2e4
    rep.line("Hand case n = 20000 cps, real time 1800 s")
    rep.kv("n tau", n * tau, ".3f")
    rep.kv("live time", 1800.0 / (1 + n * tau), ".1f", "s")
    rep.save("companion/ch30/expected/l_d_summing.txt")


if __name__ == "__main__":
    main()
