"""WE 14-8 (N/M): does the element depletion model reproduce the ANL EOL
neutron balance? The average element of A-261 is depleted at constant
power (1-day steps); its fission shares and absorption ratios at 10, 30
and 50 % are averaged over the EOL map (8 x 10 %, 6 x 30 %, 7 x 50 %
standard elements and 4 control elements at 30 %, weight 17/23 each:
equal power per fuel plate) and compared with ANL's Table 12 balance.
Writes expected/we8_deplete.txt.
"""
from __future__ import annotations

import numpy as np

import common as c
from common import data, model
from homayoun.report import Report

DAY = model.DAY


def state_at(b_pct: float, ts, ns):
    bp = 100 * (1 - ns[:, 0] / ns[0, 0])
    i = int(np.searchsorted(bp, b_pct))
    f = (b_pct - bp[i - 1]) / (bp[i] - bp[i - 1])
    return ns[i - 1] + f * (ns[i] - ns[i - 1])


# [start: solve]
def model_vs_anl(pu_factor: float = 1.0) -> dict:
    cd = c.chain_data()
    for k in ("Pu-239", "Pu-241"):      # sensitivity of the A-260 rule
        cd.sa[k] = cd.sa[k][:2] + [cd.sa[k][2] * pu_factor]
        cd.sf[k] = cd.sf[k][:2] + [cd.sf[k][2] * pu_factor]
    shape = c.anl_flux("bol")
    ts, ns, _ = model.deplete_constant_power(
        cd, shape, c.element_n0(), c.element_fission_rate(), DAY, 420)
    idx = {k: i for i, k in enumerate(model.CHAIN)}
    step = data.reg("hrr_cycle14.burnup_step_pct")
    classes = [(b + step, n, 1.0) for b, n in
               data.reg("hrr_cycle14.bol_burnup_counts")]
    classes.append((data.reg("ch11.cfe_burnup_pct") + step,
                    data.reg("hrr.n_control"), c.control_fraction()))
    out = {}
    for b, n, w in classes:
        x = state_at(b, ts, ns)[:-1]
        rf = {k: model.group_rate(cd.sf[k], shape) * x[idx[k]]
              for k in cd.sf}
        ra = {k: model.group_rate(cd.sa[k], shape) * x[idx[k]]
              for k in cd.sa}
        tot = sum(rf.values())
        for k in rf:                 # each class carries its power share
            out.setdefault("f_" + k, 0.0)
            out["f_" + k] += n * w * rf[k] / tot
        for k in ra:
            out.setdefault("a_" + k, 0.0)
            out["a_" + k] += n * w * ra[k] / tot
    wsum = sum(n * w for _, n, w in classes)
    out = {k: v / wsum for k, v in out.items()}
    return dict(m=out, classes=classes, bal=c.anl_balance_eol())
# [end: solve]


def main():
    s = model_vs_anl()
    m, bal = s["m"], s["bal"]
    fis = bal["fis"]
    ftot = sum(fis.values())
    r = Report()
    r.line("Element depletion model vs ANL LEU EOL balance (Table 12)")
    r.line("EOL map classes (B %/count/weight):")
    r.line("  " + ", ".join(f"{b:.0f}/{n}/{w:.3f}"
                            for b, n, w in s["classes"]))
    rows = []
    for k in ("U-235", "U-238", "Pu-239", "Pu-241"):
        rows.append([k, m["f_" + k], fis[k] / ftot])
    r.line("Share of fissions")
    r.table(["nuclide", "model", "ANL"], rows, ["s", ".5f", ".5f"])
    r.kv("Pu-239/U-235 fissions, model", m["f_Pu-239"] / m["f_U-235"], ".4f")
    r.kv("Pu-239/U-235 fissions, ANL", fis["Pu-239"] / fis["U-235"], ".4f")
    a = bal["abs"]
    r.line("Absorptions relative to U-235 absorption")
    rows = []
    for k in ("U-238", "Pu-239", "U-236", "Pu-240", "Pu-241"):
        rows.append([k, m["a_" + k] / m["a_U-235"], a[k] / a["U-235"]])
    r.table(["nuclide", "model", "ANL"], rows, ["s", ".5f", ".5f"])
    r.kv("alpha of U-235, model (BOL shape)",
         m["a_U-235"] / m["f_U-235"] - 1, ".4f")
    r.kv("alpha of U-235, ANL EOL", a["U-235"] / fis["U-235"] - 1, ".4f")
    r.line()
    r.line("Sensitivity: Pu-239 and Pu-241 thermal-group sigma x factor")
    rows = []
    for fac in (1.0, 1.5, 2.0):
        q = model_vs_anl(fac)["m"]
        rows.append([fac, q["f_Pu-239"] / q["f_U-235"],
                     q["a_Pu-239"] / q["a_U-235"], q["f_Pu-241"]])
    r.table(["factor", "Pu9/U5 fis", "Pu9/U5 abs", "Pu-241 fis"], rows,
            [".1f", ".4f", ".4f", ".5f"])
    r.save("companion/ch14/expected/we8_deplete.txt")


if __name__ == "__main__":
    main()
