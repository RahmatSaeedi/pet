"""Lesson 13-c: power coefficient and power defect of the HRR teaching model.

Steady temperatures of the two nodes against power, the reactivity lost from
zero power to P (power defect) and its slope (power coefficient), split into
the Doppler and water parts; then the same at half flow.
"""
from __future__ import annotations

from common import P_NOM, dollar, feedback, model, thermal
from homayoun.report import Report


# [start: solve]
def solve():
    th, fb = thermal(), feedback()
    rows = []
    for P_MW in (1.0, 2.0, 5.0, 10.0, 12.0):
        P = P_MW * 1e6
        Tf, Tc = model.steady_temps(P, th)
        dop = fb.af * (Tf - th.Tin)
        wat = fb.ac * (Tc - th.Tin)
        rows.append((P_MW, Tf, Tc, dop, wat, dop + wat))
    # power coefficient: the model is linear in P, so drho/dP = defect/P
    pc = model.power_defect(P_NOM, th, fb) / (P_NOM / 1e6)
    half = model.replace(th, Wcp=th.Wcp * 0.5, hA=th.hA * 0.5 ** th.h_exp)
    pc_half = model.power_defect(P_NOM, half, fb) / (P_NOM / 1e6)
    return rows, pc, pc_half
# [end: solve]


def main():
    rows, pc, pc_half = solve()
    D = dollar()
    rep = Report()
    rep.line("Steady state, nominal flow (inlet 38 C); drho in pcm")
    rep.table(["P MW", "T_fuel C", "T_cool C", "Doppler", "water", "defect",
               "defect $"],
              [[p, tf, tc, d * 1e5, w * 1e5, s * 1e5, s / D]
               for p, tf, tc, d, w, s in rows],
              [".0f", ".2f", ".2f", ".1f", ".1f", ".1f", ".4f"])
    rep.line()
    rep.kv("power coefficient", pc * 1e5, ".2f", "pcm/MW")
    rep.kv("  in dollars", pc / D * 100, ".3f", "cents/MW")
    d10 = rows[3]
    rep.kv("Doppler share of the defect", d10[3] / d10[5], ".3f")
    rep.kv("power coefficient at half flow", pc_half * 1e5, ".2f", "pcm/MW")
    rep.kv("  ratio half/nominal flow", pc_half / pc, ".3f")
    rep.save("companion/ch13/expected/power_coeff.txt")


if __name__ == "__main__":
    main()
