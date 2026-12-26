"""Lesson d-moderators: Lamarsh Table 5.2 thermal diffusion parameters,
derived quantities, the HRR reflector graphite (1.7 g/cm3) by density
scaling, and M^2 = L^2 + tau with Table 5.3 ages (Ch 8 derives tau)."""
from __future__ import annotations

import math

from common import MODERATORS, data, derived_from_table_ii3, fast_group
from common import graphite_hrr, model, moderator
from homayoun.report import Report
import lib_d


# [start: solve]
def solve():
    rows = []
    for name in MODERATORS:
        m = moderator(name)
        d, sa = m["D_cm"], m["sigma_a_cm"]
        ell = math.sqrt(d / sa)        # not the rounded printed L of 5.2
        rows.append((name, d, sa, ell, 3 * d,
                     model.extrapolation_distance(d), 3 * d * sa,
                     math.sqrt(6) * ell, fast_group(name)["tau_cm2"],
                     d / sa + fast_group(name)["tau_cm2"]))
    dg, sag, lg = graphite_hrr()
    rows.append(("C 1.7", dg, sag, lg, 3 * dg,
                 model.extrapolation_distance(dg), 3 * dg * sag,
                 math.sqrt(6) * lg, "-", "-"))
    da, saa, la, _ = derived_from_table_ii3("Al", lib_d.awr("Al"))
    rows.append(("Al", da, saa, la, 3 * da, model.extrapolation_distance(da),
                 3 * da * saa, math.sqrt(6) * la, "-",
                 "-"))
    return rows


def benchmark_thermal():
    """Thermal-group D and Sigma_a of the benchmark's own water and graphite
    (TECDOC-233 App. F-3 EIR two-group, App. F-1 ANL three-group; group
    below 0.625 eV) next to the Lamarsh values used in this chapter."""
    w, g = moderator("H2O"), graphite_hrr()
    eir_w, eir_g = (data.reg(f"hrr_xs2g.{k}") for k in ("water", "graphite"))
    anl_w, anl_g = (data.reg(f"hrr_xs2g.{k}") for k in ("anl_water_3g",
                                                        "anl_graphite_3g"))
    out = [("H2O", "Lamarsh 5.2", w["D_cm"], w["sigma_a_cm"]),
           ("H2O", "EIR 2-group", eir_w[1], eir_w[3]),
           ("H2O", "ANL 3-group", anl_w[2], anl_w[5]),
           ("C 1.7", "Lamarsh scaled", g[0], g[1]),
           ("C", "EIR 2-group", eir_g[1], eir_g[3]),
           ("C", "ANL 3-group", anl_g[2], anl_g[5])]
    return [(m, src, d, sa, math.sqrt(d / sa)) for m, src, d, sa in out]
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Thermal one-group parameters at 20 C (C 1.7 = HRR graphite,")
    r.line("Table 5.2 scaled by density; Al derived from Table II.3;")
    r.line("L = sqrt(D/Sa) from the D and Sa columns)")
    r.table(["medium", "D cm", "Sa 1/cm", "L cm", "l_tr cm", "d_ex cm",
             "Sa/Str"], [list(x[:7]) for x in rows],
            ["s", ".3f", ".2e", ".2f", ".2f", ".2f", ".1e"])
    r.line()
    r.table(["medium", "rms r = sqrt6 L", "tau cm2", "M2 = L2+tau"],
            [[x[0], x[7], x[8], x[9]] for x in rows],
            ["s", ".1f", ".0f", ".0f"])
    r.kv("HRR graphite density", data.reg("hrr.graphite_density"), ".2f",
         "g/cm3")
    r.line()
    r.line("Thermal group of the benchmark's own data (TECDOC-233 F-1, F-3)")
    r.table(["medium", "source", "D cm", "Sa 1/cm", "L cm"],
            [list(x) for x in benchmark_thermal()],
            ["s", "s", ".4f", ".3e", ".2f"])
    r.save("companion/ch07/expected/moderators.txt")


if __name__ == "__main__":
    main()
