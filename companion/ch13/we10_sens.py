"""WE 13-10 (M): which input matters for the fast 1.50 $ ramp?

One-at-a-time changes (A-249): Doppler coefficient +-20 %, water
coefficients +-10 %, heat-transfer coefficient hA +-20 %, fuel heat
capacity +-10 %; for the case with the benchmark's defined shutdown and the
self-limited case. Output: peak power and energy to the peak, and the
relative change against the base case.
"""
from __future__ import annotations

from common import bench_scram, data, feedback, kin, thermal
from homayoun.report import Report
from we6_fast import run, summary


# [start: solve]
def solve():
    k = kin()
    rel = data.reg("ch13.sens_ranges")
    cases = [("base", {})]
    for key, name in (("doppler_rel", "scale_f"), ("water_rel", "scale_c"),
                      ("h_rel", "scale_h"), ("cp_rel", "scale_C")):
        for sgn in (+1, -1):
            cases.append((f"{name} {1 + sgn * rel[key]:.2f}",
                          {name: 1.0 + sgn * rel[key]}))
    out = []
    for label, kw in cases:
        th = thermal(scale_h=kw.get("scale_h", 1.0),
                     scale_C=kw.get("scale_C", 1.0))
        fb = feedback(kw.get("scale_f", 1.0), kw.get("scale_c", 1.0))
        s1 = summary(run(k, th, fb, 1.50, bench_scram(), 1.0), th)
        s2 = summary(run(k, th, fb, 1.50, None, 1.0), th)
        out.append((label, s1, s2))
    return out
# [end: solve]


def main():
    out = solve()
    b1, b2 = out[0][1], out[0][2]
    rep = Report()
    rep.line("1.50 $ in 0.5 s from 1 W: one-at-a-time sensitivity")
    rep.table(["case", "P_s MW", "dP %", "E_s MJ", "P_n MW", "dP %",
               "E_n MJ", "dE %"],
              [[lab, s1["Pp"] / 1e6, 100 * (s1["Pp"] / b1["Pp"] - 1),
                s1["Ep"] / 1e6, s2["Pp"] / 1e6,
                100 * (s2["Pp"] / b2["Pp"] - 1), s2["Ep"] / 1e6,
                100 * (s2["Ep"] / b2["Ep"] - 1)] for lab, s1, s2 in out],
              ["", ".2f", "+.2f", ".3f", ".1f", "+.2f", ".3f", "+.2f"])
    rep.line("s: benchmark-defined shutdown; n: no shutdown (self-limited)")
    rep.line("scale_f: Doppler; scale_c: water; scale_h: hA; scale_C: C_f")
    rep.save("companion/ch13/expected/we10_sens.txt")


if __name__ == "__main__":
    main()
