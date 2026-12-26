"""WE 6-2 (A): Maxwellian-averaged cross sections at the moderator
temperature (HRR inlet 38 C), with Westcott g factors; Lu-176 g(T) from its
resonance parameters; thermal eta of U-235 (eq-ch06-maxavg)."""
from __future__ import annotations

import inputs as inp
from inputs import model as m
from homayoun.report import Report

CASES = [("B-10", "sigma_a", None), ("H-1", "sigma_a", None),
         ("Al-27", "sigma_a", None), ("Au-197", "sigma_g", "g_g"),
         ("U-235", "sigma_f", "g_f"), ("U-235", "sigma_g", "g_g"),
         ("Lu-176", "sigma_g", "g_g")]


# [start: solve]
def lu176_g(t_k):
    r = inp.resonances("Lu-176")
    return m.westcott_g_resonances(r["rows"], r["awr"], r["spin"], t_k)


def solve():
    t0 = inp.conv("T0_K")
    t = inp.reg("hrr.inlet_temperature") + 273.15
    rows = []
    for nuc, q, gq in CASES:
        s0 = inp.xs(nuc, q)
        g = inp.xs(nuc, gq) if gq else 1.0
        if nuc == "Lu-176":
            g = lu176_g(t)          # g at the moderator temperature
        rows.append((f"{nuc} {q[6:]}", s0, g, m.maxwell_avg_1v(s0, t, g, t0)))
    nu = float(inp.u235()["nu_bar_thermal"]["value"])
    sf, sg = rows[4][3], rows[5][3]
    eta = nu * sf / (sf + sg)
    eta0 = nu * inp.xs("U-235", "sigma_f") / (inp.xs("U-235", "sigma_f")
                                             + inp.xs("U-235", "sigma_g"))
    scan = []
    for tc in inp.reg("spectra06.T_moderator_C"):
        tk = tc + 273.15
        g_lu = lu176_g(tk)
        scan.append((tc, m.maxwell_avg_1v(inp.xs("U-235", "sigma_f"), tk,
                                          inp.xs("U-235", "g_f"), t0),
                     g_lu, m.maxwell_avg_1v(inp.xs("Lu-176", "sigma_g"),
                                            tk, g_lu, t0)))
    return t, rows, nu, eta, eta0, scan
# [end: solve]


def main():
    t, rows, nu, eta, eta0, scan = solve()
    r = Report()
    r.kv("moderator temperature", t, ".2f", "K")
    r.line()
    r.table(["reaction", "sigma0 b", "g", "sigma_avg b", "avg/sigma0"],
            [[a, b, c, d, d / b] for a, b, c, d in rows],
            ["s", ".5g", ".4f", ".5g", ".4f"])
    r.line("g of Lu-176 computed at this temperature; others: data at 293.6 K")
    r.line()
    r.kv("U-235 nu (thermal)", nu, ".4f")
    r.kv("eta at 2200 m/s", eta0, ".4f")
    r.kv("eta, Maxwellian at T (with g)", eta, ".4f")
    r.line()
    r.line("Sensitivity to the moderator temperature")
    r.table(["T C", "U-235 f avg b", "Lu-176 g", "Lu-176 avg b"],
            [list(x) for x in scan], [".0f", ".5g", ".4f", ".5g"])
    r.save("companion/ch06/expected/we2_maxwell_avg.txt")


if __name__ == "__main__":
    main()
