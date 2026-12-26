"""WE 6-3 (A): reaction rates per target atom in the Hogdahl convention,
R = sigma0 phi_th + I0 phi_e, for four reactor targets at two teaching
positions; the Westcott correction for the non-1/v Lu-176; saturation
activity per mg of target nuclide (a preview of Chapter 25)."""
from __future__ import annotations

import inputs as inp
from inputs import model as m
from homayoun.report import Report

POS = ["in-core", "flux trap"]


# [start: solve]
def lu176_g(t_k):
    r = inp.resonances("Lu-176")
    return m.westcott_g_resonances(r["rows"], r["awr"], r["spin"], t_k)


def solve():
    t = inp.reg("hrr.inlet_temperature") + 273.15
    g_lu = lu176_g(t)
    rows = []
    for p in POS:
        pos = inp.position(p)
        phi_e = pos["phi_th"] / pos["f"]
        for nuc in inp.reg("slowing06.targets_we3"):
            s0, i0 = inp.xs(nuc, "sigma_g"), inp.xs(nuc, "I_g")
            g = g_lu if nuc == "Lu-176" else 1.0
            rate = m.hogdahl_rate(g * s0, i0, pos["phi_th"], phi_e)
            th = g * s0 * pos["phi_th"] * m.BARN / rate
            atoms_per_mg = 1e-3 * m.NA / inp.isotope_mass(nuc)
            rows.append((p, nuc, s0, i0, g, rate, th,
                         rate * atoms_per_mg / 1e9))
    # sensitivity of the Te-130 and Lu-176 rates to f at the in-core position
    pos = inp.position("in-core")
    sens = []
    for nuc in ("Te-130", "Lu-176", "Mo-98"):
        s0, i0 = inp.xs(nuc, "sigma_g"), inp.xs(nuc, "I_g")
        g = g_lu if nuc == "Lu-176" else 1.0
        phi_e = pos["phi_th"] / pos["f"]
        base = m.hogdahl_rate(g * s0, i0, pos["phi_th"], phi_e)
        half = m.hogdahl_rate(g * s0, i0, pos["phi_th"], 2 * phi_e)
        sens.append((nuc, base, half / base - 1.0))
    return t, g_lu, rows, sens
# [end: solve]


def main():
    t, g_lu, rows, sens = solve()
    r = Report()
    r.kv("moderator temperature", t, ".2f", "K")
    r.kv("Lu-176 g(T) from resonance parameters", g_lu, ".4f")
    r.line()
    r.table(["position", "target", "sig0 b", "I0 b", "g", "R 1/s", "thermal",
             "A_sat GBq/mg"],
            [list(x) for x in rows],
            ["s", "s", ".4g", ".4g", ".3f", ".3e", ".3f", ".4g"])
    r.line("R per target atom; thermal = share of R from the thermal term;")
    r.line("A_sat = R x atoms of the target nuclide in 1 mg (no burn-up)")
    r.line()
    r.line("in-core: effect of halving f (twice the epithermal flux)")
    r.table(["target", "R 1/s", "change"], [[a, b, f"{100 * c:+.1f} %"] for a, b, c in sens],
            ["s", ".3e", "s"])
    r.save("companion/ch06/expected/we3_hogdahl.txt")


if __name__ == "__main__":
    main()
