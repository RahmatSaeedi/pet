"""Lesson f-neutron: neutron capture cross sections, the 1/v law and
resonances. Thermal capture cross sections, Westcott g factors and
resonance integrals of the campus reactor targets (Atlas 2006 via
Pritychenko & Mughabghab 2012, the data of Ch 6), the resonance integral a
pure 1/v absorber would have, and the Lu-176 capture cross section rebuilt
from its ENDF/B-VIII.0 resonance parameters (single-level, 0 K; Ch 6 code).

Outputs: expected/neutron_xs.txt, diagrams/data/ch03-onev.csv
"""
from __future__ import annotations

import math

import numpy as np

import common  # noqa: F401
from common import data, model, Report, write_csv
from homayoun.chapters import load

M6 = load(6, "model")
TARGETS = ["Cu-63", "Co-59", "Au-197", "Lu-176", "Yb-176", "Mo-98",
           "Te-130"]


ri_one_over_v = model.ri_one_over_v


def xs(nuc: str, key: str) -> float:
    v = data.nuclear()["neutron_xs"]["nuclides"][nuc].get(key)
    return float("nan") if v is None else float(v["value"])


def main() -> None:
    conv = data.nuclear()["neutron_xs"]["conventions"]
    e0, e_cd = conv["E0_eV"]["value"], conv["E_cd_eV"]["value"]
    r = Report()
    r.line("Capture data of reactor targets (Atlas 2006 via PM2012)")
    r.line(f"I_1/v = 2 sigma0 sqrt(E0/E_cd), E0 = {e0} eV, E_cd = {e_cd} eV")
    r.line()
    rows = []
    for n in TARGETS:
        s0, g, i0 = xs(n, "sigma_g"), xs(n, "g_g"), xs(n, "I_g")
        i1v = ri_one_over_v(s0, e0, e_cd)
        rows.append([n, s0, "-" if math.isnan(g) else g, i0, i1v,
                     i0 / i1v])
    r.table(["target", "sigma0 b", "g", "I0 b", "I_1/v b", "I0/I_1/v"],
            rows, ["s", ".4g", ".4g", ".4g", ".4g", ".3g"])
    r.line()
    res = data.nuclear()["neutron_xs"]["resonances"]["Lu-176"]
    rows_r = res["rows"]
    awr, spin = res["AWR"], res["spin"]
    r.line(f"Lu-176: first resonance at {rows_r[0][0]} eV; capture rebuilt")
    r.line("from the resolved resonances (single-level, 0 K)")
    tab = []
    for e in (0.0253, 0.0632, 0.1413, 0.5, 1.0):
        s = float(M6.slbw_capture(np.array([e]), rows_r, awr, spin)[0])
        tab.append([e, s, xs("Cu-63", "sigma_g") * math.sqrt(e0 / e)])
    r.table(["E eV", "Lu-176 sigma b", "Cu-63 1/v b"], tab,
            [".4f", ".4g", ".3f"])
    r.save("companion/ch03/expected/neutron_xs.txt")
    grid = np.logspace(math.log10(0.005), math.log10(10.0), 400)
    lu = M6.slbw_capture(grid, rows_r, awr, spin)
    cu = xs("Cu-63", "sigma_g") * np.sqrt(e0 / grid)
    write_csv("diagrams/data/ch03-onev.csv", ["E", "lu", "cu"],
              [[float(a), float(b), float(c)] for a, b, c in
               zip(grid, lu, cu)])


if __name__ == "__main__":
    main()
