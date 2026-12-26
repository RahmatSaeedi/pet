"""WE 9-8 (N): thermal-group homogenized constants of the HRR LEU plate cell.
Flux-volume weighting with the collision-probability fluxes (and with a
flat flux), reaction-rate check, the delivered D = 1/(3 Sigma_tr) with the
flux-weighted transport cross section, the thick-layer (series/parallel)
thought experiment with the layer optical thicknesses that rule it out, and a
comparison with the published EIR WIMS-D thermal-group constants
(TECDOC-233 F-3) that Chapter 10 uses."""
from __future__ import annotations

import numpy as np

from common import meat_anl, model, reg, thermal_cp
from homayoun.report import Report


# [start: solve]
def solve():
    meat = meat_anl("leu")
    cp = thermal_cp(meat)
    tr = cp["regions"]
    w, phi = tr["widths"], cp["avg"]
    nusf = [tr["nusf"], 0.0, 0.0, 0.0]
    d = [1.0 / (3.0 * s) for s in tr["st"]]
    res = {}
    for name, ph in (("CP flux", phi), ("flat flux", [1.0] * 4)):
        sa = model.homogenize(tr["sa"], ph, w)
        nf = model.homogenize(nusf, ph, w)
        st = model.homogenize(tr["st"], ph, w)
        res[name] = {"sa": sa, "nusf": nf, "d_tr": 1.0 / (3.0 * st),
                     "d_par": model.homogenize(d, ph, w),
                     "d_perp": float(np.sum(np.array(ph) * w)
                                     / np.sum(np.array(ph) * w / np.array(d)))}
    # reaction-rate check: Sigma_hom * phi_avg * width = sum of region rates
    phi_cell = model.homogenize(phi, [1, 1, 1, 1], w)
    rate_reg = sum(tr["sa"][i] * phi[i] * w[i] for i in range(4))
    rate_hom = res["CP flux"]["sa"] * phi_cell * sum(w)
    eir = reg("hrr_xs2g.fuel_leu_bu0")
    eir_th = {"D2": eir[1], "Sa2": eir[3], "nuSf2": eir[5]}
    res["layers"] = list(zip(("meat", "clad", "water", "extra"), w,
                             tr["st"]))
    return res, (rate_reg, rate_hom), eir_th
# [end: solve]


def main():
    res, rates, eir = solve()
    r = Report()
    rows = []
    for k, lab in (("sa", "Sigma_a 1/cm"), ("nusf", "nu Sigma_f 1/cm"),
                   ("d_tr", "D = 1/(3 Sigma_tr) cm")):
        rows.append([lab, res["flat flux"][k], res["CP flux"][k]])
    r.table(["thermal group", "flat", "CP"], rows, ["s", ".5f", ".5f"])
    r.line()
    r.line("Thick-layer thought experiment (Fick's law in each layer;")
    r.line("NOT valid here, see the optical thicknesses below)")
    r.table(["layer rule", "flat", "CP"],
            [["D parallel cm", res["flat flux"]["d_par"],
              res["CP flux"]["d_par"]],
             ["D perpendicular cm", res["flat flux"]["d_perp"],
              res["CP flux"]["d_perp"]]], ["s", ".5f", ".5f"])
    r.line()
    r.line("Transport optical thickness Sigma_tr w of each half-cell layer")
    r.table(["layer", "w cm", "Sigma_tr", "Sigma_tr w"],
            [[n, w, st, st * w] for n, w, st in res["layers"]],
            ["s", ".4f", ".4f", ".4f"])
    r.kv("whole half cell", sum(st * w for _, w, st in res["layers"]),
         ".4f")
    r.line()
    c = res["CP flux"]
    r.kv("k_inf,th = nu Sigma_f / Sigma_a (CP)", c["nusf"] / c["sa"], ".5f")
    r.kv("absorption rate: regions", rates[0], ".6e")
    r.kv("absorption rate: homogenized", rates[1], ".6e")
    r.line()
    r.line("EIR WIMS-D thermal group (published), ratio CP / EIR")
    r.table(["constant", "EIR", "CP / EIR"],
            [["D2", eir["D2"], c["d_tr"] / eir["D2"]],
             ["Sigma_a2", eir["Sa2"], c["sa"] / eir["Sa2"]],
             ["nu Sigma_f2", eir["nuSf2"], c["nusf"] / eir["nuSf2"]]],
            ["s", ".5f", ".4f"])
    r.save("companion/ch09/expected/we8_homog.txt")


if __name__ == "__main__":
    main()
