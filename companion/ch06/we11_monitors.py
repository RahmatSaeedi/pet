"""WE 6-11 (D): choosing flux monitors for the four HRR teaching positions.

Criterion 1: relative uncertainty of f from one bare / Cd-covered pair,
  u_f^2 = (u_R R/(R - 1))^2 + u_Q0^2, with u_R = sqrt(2) x counting unc.
Criterion 2: sensitivity of I0 to the epithermal shape alpha, from the
  effective resonance energy computed from the ENDF/B-VIII.0 levels."""
from __future__ import annotations

import math

import inputs as inp
from inputs import model as m
from homayoun.report import Report

MON = ["Au-197", "Co-59", "In-115", "Zr-94", "Zr-96"]


# [start: solve]
def q0_unc(nuc):
    s, i = inp.xs_entry(nuc, "sigma_g"), inp.xs_entry(nuc, "I_g")
    us = float(s.get("unc", 0.0)) / float(s["value"])
    ui = (float(i["unc"]) / float(i["value"]) if "unc" in i
          else float(inp.reg("cdratio06.data_unc_rel")))
    return float(i["value"]) / float(s["value"]), math.hypot(us, ui)


def f_unc(nuc, f):
    q0, uq = q0_unc(nuc)
    rcd = m.cd_ratio(1.0, q0, f)
    ur = math.sqrt(2.0) * float(inp.reg("cdratio06.meas_rel_unc"))
    return 100 * math.hypot(ur * rcd / (rcd - 1.0), uq)


def er_and_alpha(nuc):
    r = inp.resonances(nuc)
    er = m.effective_er(r["rows"], r["awr"], r["spin"])
    s0, i0 = inp.xs(nuc, "sigma_g"), inp.xs(nuc, "I_g")
    e_cd = inp.conv("E_cd_eV")
    return er, [m.i0_alpha(i0, s0, er, a, e_cd) / i0 for a in (-0.05, 0.05)]


def solve():
    pos = inp.positions()
    table = [(n, q0_unc(n)[0], [f_unc(n, p["f"]) for p in pos]) for n in MON]
    best = [min(MON, key=lambda n: f_unc(n, p["f"])) for p in pos]
    alpha = [(n,) + er_and_alpha(n) for n in ("Au-197", "Co-59", "In-115")]
    return pos, table, best, alpha
# [end: solve]


def main():
    pos, table, best, alpha = solve()
    r = Report()
    r.line("Relative standard uncertainty of f (%) from one monitor pair")
    names = ["trap", "in-core", "graphite", "pneum."]
    r.table(["monitor", "Q0"] + names, [[n, q] + u for n, q, u in table],
            ["s", ".3g"] + [".1f"] * len(names))
    r.line("f at the positions: " + ", ".join(f"{p['f']:g}" for p in pos))
    r.table(["position", "best single monitor"],
            [[a, b] for a, b in zip(names, best)], ["s", "s"])
    r.line()
    r.line("Effective resonance energy and I0(alpha)/I0(0)")
    r.table(["monitor", "Er eV", "alpha=-0.05", "alpha=+0.05"],
            [[n, er, a, b] for n, er, (a, b) in alpha], ["s", ".4g", ".4f", ".4f"])
    r.save("companion/ch06/expected/we11_monitors.txt")


if __name__ == "__main__":
    main()
