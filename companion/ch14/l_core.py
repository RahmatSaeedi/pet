"""Lesson sec-ch14-f-core: from the cell to the core. The benchmark BOL
core (8 x 5 %, 6 x 25 %, 7 x 45 % standard elements, 4 control elements
at 25 %) with equal weights (A-262); the leakage is fitted once at BOL
from the ANL keff and the EOL core (+5 %) is predicted in two forms:

  k form:   k_eff = P_NL <k_inf(B)>          (multiplicative non-leakage)
  rho form: rho_core = <rho_inf(B)> - rho_L   (textbook LRM, additive)

Also the single-batch burnup B1 of each form. Writes expected/l_core.txt.
"""
from __future__ import annotations

import common as c
from common import data, model
import lib_cfh as L
from homayoun.report import Report


# [start: solve]
def predict(w_ctrl: float = 1.0) -> dict:
    s = L.core_states(w_ctrl)
    k_bol, k_eol = c.anl_keff("bol"), c.anl_keff("eol")
    kb = L.mean_kinf(s["bol"], s["w"])          # <k_inf> at BOL
    ke = L.mean_kinf(s["eol"], s["w"])
    p_nl = k_bol / kb                            # fitted once at BOL
    k_form = p_nl * ke                           # predicted EOL keff
    rb = L.mean_rhoinf(s["bol"], s["w"])
    re_ = L.mean_rhoinf(s["eol"], s["w"])
    rho_l = rb - model.rho(k_bol)                # leakage reactivity
    rho_form = re_ - rho_l                       # predicted EOL rho
    return dict(s=s, kb=kb, ke=ke, p_nl=p_nl, k_form=k_form, rb=rb, re=re_,
                rho_l=rho_l, rho_form=rho_form, k_bol=k_bol, k_eol=k_eol)
# [end: solve]


def centres() -> list:
    """The seven printed k of this core (TECDOC-233 Table 2-16, keys bench16):
    rods-out reactivity at BOL and EOL, their difference, and B1 when the
    leakage is fitted to that k instead of ANL's."""
    fit = L.kinf_fit(*data.reg("ch14.lrm_settings")["fit_range_pct"])
    kb = predict(1.0)["kb"]
    rows = []
    for lab, k0, k1 in zip(data.reg("bench16.labs"), data.reg("bench16.keff_leu_bol"),
                           data.reg("bench16.keff_leu_eol")):
        r0, r1 = 1e5 * model.rho(k0), 1e5 * model.rho(k1)
        rows.append([lab, k0, k1, r0, r1, r0 - r1,
                     model.lrm_single_batch(fit["k0"], fit["a"], k0 / kb)])
    return rows


def main():
    fit = L.kinf_fit(*data.reg("ch14.lrm_settings")["fit_range_pct"])
    r = Report()
    r.line("From the cell to the core: benchmark BOL map, equal weights")
    p = predict(1.0)
    r.kv("mean burnup BOL (equal weights)", sum(p["s"]["bol"]) / 25, ".2f",
         "%")
    r.kv("<kinf>_BOL", p["kb"], ".5f")
    r.kv("<kinf>_EOL", p["ke"], ".5f")
    r.kv("ANL keff BOL, EOL", f"{p['k_bol']:.5f}, {p['k_eol']:.5f}")
    r.kv("P_NL = keff_BOL / <kinf>_BOL", p["p_nl"], ".5f")
    r.kv("predicted k_EOL (k form)", p["k_form"], ".5f")
    r.kv("<rho_inf>_BOL, <rho_inf>_EOL", f"{p['rb']:.5f}, {p['re']:.5f}")
    r.kv("rho_L = <rho_inf>_BOL - rho_BOL", p["rho_l"], ".5f")
    r.kv("predicted rho_EOL (rho form)", 1e5 * p["rho_form"], ".0f", "pcm")
    r.kv("predicted k_EOL (rho form)", 1 / (1 - p["rho_form"]), ".5f")
    sw_anl = 1e5 * (model.rho(p["k_bol"]) - model.rho(p["k_eol"]))
    sw_k = 1e5 * (model.rho(p["k_bol"]) - model.rho(p["k_form"]))
    sw_r = 1e5 * (model.rho(p["k_bol"]) - p["rho_form"])
    r.kv("cycle swing ANL", sw_anl, ".0f", "pcm")
    r.kv("cycle swing k form", sw_k, ".0f", "pcm")
    r.kv("cycle swing rho form", sw_r, ".0f", "pcm")
    r.kv("ratio d rho_core / d<rho_inf>", sw_k / (1e5 * (p["rb"] - p["re"])),
         ".3f")
    r.kv("first-order ratio 1/P_NL (equal k_i)", 1 / p["p_nl"], ".3f")
    r.line()
    r.line("Single-batch burnup B1 (whole core at one burnup)")
    b1_k = model.lrm_single_batch(fit["k0"], fit["a"], p["p_nl"])
    b1_r = model.lrm_b1_rho(fit["rho0"], fit["A"], p["rho_l"])
    r.kv("B1 (k form) = (k0 - 1/P_NL)/a", b1_k, ".2f", "%")
    r.kv("B1 (rho form) = (rho0 - rho_L)/A", b1_r, ".2f", "%")
    # check with the table itself (not the fitted line)
    target = 1.0 / p["p_nl"]
    bs, ks = c.kinf_table()
    b1_tab = None
    for i in range(1, len(bs) - 1):
        if ks[i] >= target >= ks[i + 1]:
            b1_tab = bs[i] + (ks[i] - target) / (ks[i] - ks[i + 1]) * 5.0
    r.kv("B1 from the table (k form)", b1_tab, ".2f", "%")
    r.line()
    q = predict(c.control_fraction())
    r.line("Sensitivity: control elements weighted 17/23 (U-235 share)")
    r.kv("<kinf>_BOL", q["kb"], ".5f")
    r.kv("P_NL", q["p_nl"], ".5f")
    r.kv("predicted k_EOL (k form)", q["k_form"], ".5f")
    r.kv("predicted rho_EOL (rho form)", 1e5 * q["rho_form"], ".0f", "pcm")
    r.line()
    r.line("The same core by seven centres (TECDOC-233 Table 2-16), rods out")
    rows = centres()
    r.table(["centre", "k BOL", "k EOL", "rho BOL", "rho EOL", "swing", "B1 %"],
            rows, ["", ".4f", ".4f", ".0f", ".0f", ".0f", ".1f"])
    for i, name in ((5, "swing, smallest and largest"),
                    (6, "B1, smallest and largest")):
        v = [x[i] for x in rows]
        r.kv(name, f"{min(v):.1f}, {max(v):.1f}")
    r.line("rho in pcm; B1 with P_NL fitted to the k BOL of that centre")
    r.save("companion/ch14/expected/l_core.txt")


if __name__ == "__main__":
    main()
