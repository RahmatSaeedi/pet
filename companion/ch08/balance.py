"""Lesson 8-b: the slowing-down density of the HRR-like mixture and where
the neutrons are absorbed, per fission-source neutron.

Ultra-fine solution (common.spectrum) with the fission source; q at the
four-group boundaries (A-143) and the absorption in each range split by
nuclide; the thermal group absorbs what reaches the cut-off (Ch 6 thermal
data, Maxwellian at 293.6 K).
"""
from __future__ import annotations

import numpy as np

from common import data, mixture, model, nxv, spectrum, thermal_constants, xs_func

NUC = ["U-238", "U-235", "H-1+O-16", "Al-27"]


def absorption_parts(sp, mix):
    E = sp["E"]
    v = np.sqrt(float(data.nuclear()["neutron_xs"]["conventions"]["E0_eV"]["value"]) / E)
    parts = {
        "U-238": mix["U-238"] * model.BARN * sp["cap8"],
        "U-235": mix["U-235"] * model.BARN * (nxv("U-235", "sigma_f")
                                               + nxv("U-235", "sigma_g")) * v,
        "H-1+O-16": model.BARN * (mix["H-1"] * xs_func("H-1", "capture_b")(E)
                                  + mix["O-16"] * xs_func("O-16", "capture_b")(E)),
        "Al-27": mix["Al-27"] * model.BARN * nxv("Al-27", "sigma_g") * v,
    }
    return {k: a * sp["phi"] * sp["du"] for k, a in parts.items()}


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    mix = mixture()
    sp = spectrum(mix, T)
    rate = absorption_parts(sp, mix)
    b = data.reg("slowing08.four_group_bounds_eV")[:4]     # 20 MeV ... 0.625
    rows = []
    for hi, lo in zip(b[:-1], b[1:]):
        m = (sp["E"] <= hi) & (sp["E"] > lo)
        rows.append((hi, lo, [float(rate[k][m].sum()) for k in NUC]))
    q_edges = [float(np.interp(-x, -sp["E_top"] * np.exp(-sp["u"]), sp["q"]))
               for x in b]
    th = thermal_constants(mix, T)
    q_th = float(sp["q"][-1])
    f_th = th["sig_f"] / th["sig_a"]
    return rows, q_edges, q_th, f_th
# [end: solve]


def main():
    from homayoun.report import Report
    rows, q_edges, q_th, f_th = solve()
    r = Report()
    r.line("Per fission-source neutron (infinite HRR-like mixture, 293.6 K)")
    r.line()
    r.table(["range (eV)"] + NUC,
            [[f"{lo:.4g}-{hi:.4g}"] + v for hi, lo, v in rows],
            ["s"] + [".4f"] * len(NUC))
    r.line()
    r.table(["boundary (eV)", "q"],
            [[format(x, ".4g"), q] for x, q in
             zip(data.reg("slowing08.four_group_bounds_eV")[:4], q_edges)],
            ["s", ".4f"])
    r.kv("absorbed in the thermal group", q_th, ".4f")
    r.kv("of which U-235 fission (share)", f_th, ".4f")
    r.save("companion/ch08/expected/balance.txt")


if __name__ == "__main__":
    main()
