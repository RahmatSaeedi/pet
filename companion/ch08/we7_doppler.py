"""WE 8-7 (N): Doppler broadening and the resonance escape probability.

The mixture of WE 8-2 at the reference temperature (A-141) and with the
fuel hot (600 K, A-141; the moderator spectrum unchanged). I_eff and p by
NR, WR and the ultra-fine numerical solution; the change of p per kelvin
compared with the published fuel-temperature coefficient of the LEU core
(hrr.alpha_doppler, TECDOC-643, ANL).

Second table: the six values of the lesson side by side, so that only one thing
changes at a time: the method (numerical or narrow-resonance), the dilution
(mixture or fuel plates) and the temperature range (293.6 to 600 K, or the 38 to
50 C of the report). The report's own k values from 20 to 200 C are carried to
293.6-600 K with ln k linear in sqrt(T): an extrapolation, not a printed value.
"""
from __future__ import annotations

import math

import numpy as np

from common import data, model
from homayoun.report import Report
import we2_resonance


# [start: solve]
def solve():
    T1 = float(data.reg("slowing08.temperature_K"))
    T2 = float(data.reg("slowing08.doppler_hot_K"))
    cold = we2_resonance.solve(T1)
    hot = we2_resonance.solve(T2)
    rows = []
    for k in ("inf", "NR", "WR", "numeric"):
        p1, p2 = cold["p"][k], hot["p"][k]
        dlnp = (p2 - p1) / p1 / (T2 - T1)
        rows.append((k, cold["I"][k], hot["I"][k], p1, p2, dlnp))
    return T1, T2, rows, float(data.reg("hrr.alpha_doppler"))
# [end: solve]


C0 = 273.15


def coefficient(T1, T2, dilute, method):
    """(1/p) dp/dT between two fuel temperatures. The slowing-down power of the
    mixture is kept in p, so a changed dilution acts only through I_eff."""
    base = we2_resonance.solve(T1)
    lnp = []
    for T in (T1, T2):
        d = we2_resonance.solve(T, dilute)
        lnp.append(-d["I"][method] * d["N8"] * model.BARN / base["xs"])
    return (math.exp(lnp[1] - lnp[0]) - 1) / (T2 - T1), d["s_d"]


def published(T1, T2):
    """The report's k(T fuel), 20 to 200 C, carried to T1-T2 with sqrt(T)."""
    t = np.array(data.reg("hrr_lattice.fuel_temp_leu"), float)
    b, a = np.polyfit(np.sqrt(t[:, 0] + C0), np.log(t[:, 1]), 1)
    res = float(np.abs(np.log(t[:, 1]) - (a + b * np.sqrt(t[:, 0] + C0))).max())
    return b * (math.sqrt(T2) - math.sqrt(T1)) / (T2 - T1), res


def six(r, T1, T2):
    plates = 521.9 / we2_resonance.solve(T1)["s_d"]      # fig_lattice.txt, shaded plates
    r.line()
    r.line("the same quantity, one change at a time (10^-5 per K)")
    rows = []
    for name, dil in (("mixture", 1.0), ("plates", plates)):
        for method in ("numeric", "NR"):
            a, sd = coefficient(T1, T2, dil, method)
            b, _ = coefficient(38 + C0, 50 + C0, dil, method)
            rows.append([name, sd, method, 1e5 * a, 1e5 * b])
    r.table(["case", "sigma_d b", "method", f"{T1:g}-{T2:g} K", "38-50 C"], rows,
            ["", ".0f", "", ".2f", ".2f"])
    pub = 1e5 * float(data.reg("hrr.alpha_doppler"))
    far, res = published(T1, T2)
    r.kv("report, printed, 38-50 C", pub, ".2f")
    r.kv("report's k(20-200 C) carried to our range with sqrt(T)", 1e5 * far, ".2f")
    r.kv("largest misfit of ln k", res, ".1e")
    m = rows[0][3]
    r.kv("mixture numeric / report, as printed (two ranges)", m / pub, ".2f")
    r.kv("mixture numeric / report, one range (293.6-600 K)", m / (1e5 * far), ".2f")
    r.kv("mixture numeric / report, one range (38-50 C)", rows[0][4] / pub, ".2f")
    r.kv("plates numeric / report, 38-50 C", rows[2][4] / pub, ".2f")
    r.kv("plates NR / plates numeric, 293.6-600 K", rows[3][3] / rows[2][3], ".2f")
    r.kv("part of the difference removed by the plates, 38-50 C",
         (rows[0][4] - rows[2][4]) / (rows[0][4] - pub), ".2f")


def main():
    T1, T2, rows, a_d = solve()
    r = Report()
    r.line(f"U-238 resonances below 1 keV; fuel at {T1:g} K and {T2:g} K")
    r.table(["method", "I cold", "I hot", "p cold", "p hot", "dlnp/dT"],
            [list(x) for x in rows], ["s", ".2f", ".2f", ".5f", ".5f", ".3e"])
    r.kv("published LEU Doppler coefficient", a_d, ".3e", "dk/k per K")
    num = rows[-1][5]
    r.kv("numeric dlnp/dT / published", num / a_d, ".2f")
    six(r, T1, T2)
    r.save("companion/ch08/expected/we7_doppler.txt")


if __name__ == "__main__":
    main()
