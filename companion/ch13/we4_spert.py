"""WE 13-4 (M): published SPERT I D-12/25 step transients against the
Nordheim-Fuchs trends.

Data: IDO-16883 Table C-I (register spert13.d1225_runs): inverse period
alpha0, step in dollars, peak power, energy to the peak. Checks:
(1) prompt-critical relation alpha0 = (rho$ - 1)/(l/beta) for runs above
    prompt critical, slope fitted through the origin -> l/beta, against the
    measured 8.16 ms;
(2) power law P_max = c alpha0^n on 10 <= alpha0 <= 300 1/s (A-248) against
    the published 0.13 alpha0^1.72 and the NF exponent 2;
(3) NF reading: gamma$ (dollars per MJ) from P_max and from E_peak.
"""
from __future__ import annotations

import numpy as np

from common import data, model
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    r = data.reg("spert13.d1225_runs")
    a = np.array(r["alpha0"], float)
    rd = np.array(r["dk_dollar"], float)
    P = np.array(r["p_peak_MW"], float)
    E = np.array(r["e_peak_MWs"], float)
    lb = float(data.reg("spert13.d1225_l_over_beta_ms")) * 1e-3   # s
    sup = rd > 1.1
    x, y = rd[sup] - 1.0, a[sup]
    lb_fit = float(np.sum(x * x) / np.sum(x * y))                  # s
    lo, hi = data.reg("ch13.spert_fit_range")
    m = (a >= lo) & (a <= hi)
    c, n = model.power_law_fit(a[m], P[m])
    c2 = float(np.exp(np.mean(np.log(P[m]) - 2.0 * np.log(a[m]))))
    ce, ne = model.power_law_fit(a[m], E[m])
    # NF: P_max = a^2 (l/beta) / (2 g$), E_peak = a (l/beta) / g$  (g$ in 1/MJ)
    g_from_P = a[m] ** 2 * lb / (2.0 * P[m])
    g_from_E = a[m] * lb / E[m]
    fit = data.reg("spert13.d1225_fit")
    return dict(a=a, rd=rd, P=P, E=E, lb=lb, lb_fit=lb_fit,
                n_sup=int(sup.sum()),
                n_fit=int(m.sum()), c=c, n=n, c2=c2, ce=ce, ne=ne,
                gP=g_from_P, gE=g_from_E, am=a[m], fit=fit)
# [end: solve]


def main():
    s = solve()
    rep = Report()
    rep.line("SPERT I D-12/25 step tests (IDO-16883 Table C-I)")
    rep.kv("runs in the table (kept)", len(s["a"]), "d")
    rep.kv("runs above 1.1 $", s["n_sup"], "d")
    rep.kv("l/beta from (rho$ - 1)/alpha0", s["lb_fit"] * 1e3, ".3f", "ms")
    rep.kv("  the report's fit of the same tests", s["lb"] * 1e3, ".2f", "ms")
    nz = data.entry("spert13.d1225_noise_l_over_beta_ms")
    rep.kv("  from noise, sub-critical core", f"{nz['value']:.1f} +- {nz['unc']:.1f}", "", "ms")
    rep.line()
    rep.kv("runs with 10 <= alpha0 <= 300", s["n_fit"], "d")
    rep.kv("P_max = c alpha0^n: n", s["n"], ".3f")
    rep.kv("                    c", s["c"], ".4f", "MW")
    rep.kv("published fit: n", s["fit"]["exponent"], ".2f")
    rep.kv("               c", s["fit"]["coef_MW"], ".2f", "MW")
    rep.kv("best c with n fixed at 2 (NF)", s["c2"], ".5f", "MW")
    rep.kv("E_peak = c alpha0^n: n", s["ne"], ".3f")
    rep.kv("                     c", s["ce"], ".4f", "MW s")
    j = np.argsort(s["am"])[[0, -1]]
    e = s["E"][(s["a"] >= 10) & (s["a"] <= 300)]
    rep.kv("E_peak at the two ends", f"{e[j[0]]:.2f} and {e[j[1]]:.2f} MW s at "
           f"{s['am'][j[0]]:.1f} and {s['am'][j[1]]:.0f} 1/s")
    rep.line()
    rep.line("NF reading of the energy coefficient gamma$ ($ per MW s)")
    o = np.argsort(s["am"])
    pick = o[::5].tolist() + ([o[-1]] if (len(o) - 1) % 5 else [])
    rep.table(["alpha0 1/s", "from P_max", "from E_peak"],
              [[s["am"][i], s["gP"][i], s["gE"][i]] for i in pick],
              [".1f", ".4f", ".4f"])
    rep.kv("exponent of gamma$ ~ alpha0^m, m = 2 - n", 2.0 - s["n"], ".3f")
    rep.save("companion/ch13/expected/we4_spert.txt")
    write_csv("diagrams/data/ch13-spert.csv", ["a", "p", "e"],
              [[a, p, e] for a, p, e in sorted(zip(s["a"], s["P"], s["E"]))])
    aa = np.logspace(0, np.log10(320), 60)
    write_csv("diagrams/data/ch13-spert-fit.csv", ["a", "fit", "pub", "nf"],
              [[x, s["c"] * x ** s["n"], s["fit"]["coef_MW"] *
                x ** s["fit"]["exponent"], s["c2"] * x ** 2] for x in aa])


if __name__ == "__main__":
    main()
