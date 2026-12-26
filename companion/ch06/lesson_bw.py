"""Lesson c-bw: the single-level Breit-Wigner capture cross section of the
4.9 eV level of Au-197 (ENDF/B-VIII.0 parameters, 0 K): values at E_r,
E_r +- Gamma/2 and far away, and the low-energy (1/v) limit of this one
level compared with the full level set and the evaluated 2200 m/s value."""
from __future__ import annotations

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report


# [start: solve]
def solve(nuc="Au-197"):
    r = inp.resonances(nuc)
    row = next(x for x in r["rows"] if x[0] > 0)
    e_r, j, gn, gg = row
    gam = gn + gg
    gj = m.spin_factor(j, r["spin"])
    pk = m.peak_sigma0(e_r, gn, gam, gj, r["awr"])
    pts = [e_r - 10 * gam, e_r - gam / 2, e_r, e_r + gam / 2, e_r + 10 * gam]
    one = m.slbw_capture(np.array(pts), [row], r["awr"], r["spin"])
    low = [0.0253, 0.1, 1.0]
    one_low = m.slbw_capture(np.array(low), [row], r["awr"], r["spin"])
    all_low = m.slbw_capture(np.array(low), r["rows"], r["awr"], r["spin"])
    return dict(e_r=e_r, gn=gn, gg=gg, gam=gam, gj=gj, pk=pk,
                cap_pk=pk * gg / gam, pts=list(zip(pts, one)),
                low=list(zip(low, one_low, all_low)),
                data=inp.xs(nuc, "sigma_g"))
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("Au-197, first level (single-level Breit-Wigner, 0 K)")
    r.kv("E_r", s["e_r"], ".4f", "eV")
    r.kv("Gamma_n, Gamma_gamma", f"{1e3 * s['gn']:.2f}, {1e3 * s['gg']:.2f}", "", "meV")
    r.kv("g_J", s["gj"], ".4f")
    r.kv("sigma_pk = (4 pi/k^2) g_J Gn/G", s["pk"], ".5g", "b")
    r.kv("capture peak sigma_pk Gg/G", s["cap_pk"], ".5g", "b")
    r.line()
    r.table(["E eV", "capture b", "ratio to peak"],
            [[e, c, c / s["cap_pk"]] for e, c in s["pts"]], [".5f", ".5g", ".4f"])
    r.line("rows: E_r - 10G, E_r - G/2, E_r, E_r + G/2, E_r + 10G")
    r.line()
    r.line("low-energy limit: this level alone vs all stored levels")
    r.table(["E eV", "one level b", "all levels b", "one level x sqrt(E/E0)"],
            [[e, a, b, a * (e / 0.0253) ** 0.5] for e, a, b in s["low"]],
            [".4f", ".4g", ".4g", ".4g"])
    r.kv("evaluated sigma_gamma at 0.0253 eV", s["data"], ".5g", "b")
    r.save("companion/ch06/expected/lesson_bw.txt")


if __name__ == "__main__":
    main()
