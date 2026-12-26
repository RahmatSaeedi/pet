"""Lesson 11-f-xs: group absorption cross sections and strengths of the
teaching targets (A-207, A-208), term by term for a hand check.

Thermal group (two-group flux phi_2 of the n v-bar kind, D-904):
sigma_2 = g sigma_0 (sqrt(pi)/2) sqrt(T0/T)       (eq-ch11-group-xs)
Fast group (1/E spectrum from 0.625 eV to E_top):
sigma_1 = I / ln(E_top / 0.625 eV)                (eq-ch11-fast-xs)
Strength s_g = sum_i N_i sigma_g,i                (eq-ch11-strength)
"""
from __future__ import annotations

from common import xs
from homayoun.report import Report
from targets import target, thermal_factor, lethargy_width

BARN = 1e-24


# [start: solve]
def solve():
    out = {}
    for nm in ("Lu", "Cu", "Te"):
        t = target(nm)
        out[nm] = t
    return thermal_factor(), lethargy_width(), out
# [end: solve]


def main():
    ft, du, out = solve()
    r = Report()
    r.kv("factor (sqrt(pi)/2) sqrt(T0/T)", ft, ".4f")
    r.kv("lethargy width ln(E_top/0.625 eV)", du, ".4f")
    r.line("Lu-176 data: sigma_0 %.1f b, g %.4f, I %.0f b" % (
        xs("Lu-176", "sigma_g"), xs("Lu-176", "g_g"), xs("Lu-176", "I_g")))
    r.line("Lu-175 data: sigma_0 %.2f b, g %.4f, I %.0f b" % (
        xs("Lu-175", "sigma_g"), xs("Lu-175", "g_g"), xs("Lu-175", "I_g")))
    r.line("Cu-63 data: I %.2f b" % xs("Cu-63", "I_g"))
    r.line()
    rows = []
    for nm, t in out.items():
        for lab, n, s2, s1 in t["parts"]:
            rows.append([nm, lab, n, s2, s1 if s1 is not None else 0.0,
                         n * s2 * BARN, n * (s1 or 0.0) * BARN])
    r.table(["target", "part", "atoms", "sig2 b", "sig1 b", "s2 cm2",
             "s1 cm2"], rows,
            ["s", "s", ".4e", ".2f", ".3f", ".3e", ".3e"])
    r.line()
    r.table(["target", "mass g", "s1 cm2", "s2 cm2", "s2/s1"],
            [[nm, t["mass_g"], t["s"][0], t["s"][1],
              t["s"][1] / t["s"][0] if t["s"][0] else float("inf")]
             for nm, t in out.items()],
            ["s", ".3g", ".3e", ".3e", ".1f"])
    # copper: the resonance integral in the data is that of Cu-63
    miss = sorted({m.replace("Cu (nat)", "Cu-65")
                   for t in out.values() for m in t["missing_ri"]})
    r.line("resonance capture left out (fast group set to 0): " + ", ".join(miss))
    lu = out["Lu"]["parts"]
    tot = out["Lu"]["s"]
    r.kv("Lu-175 share of the Lu target, thermal", 100 * lu[1][1] * lu[1][2] * BARN
         / tot[1], ".2f", "%", 42)
    r.kv("Lu-175 share of the Lu target, fast", 100 * lu[1][1] * lu[1][3] * BARN
         / tot[0], ".0f", "%", 42)
    r.save("companion/ch11/expected/l_xs.txt")


if __name__ == "__main__":
    main()
