"""WE 14-9 (M): the linear reactivity model against the benchmark. The
leakage is fitted once at BOL (ANL keff 1.02127) and the EOL core (+5 %
on every element) is predicted and compared with ANL's 1.00142, in four
variants: (a) k form with the ANL table, equal weights; (b) k form with the
5-50 % straight line (A-262); (c) control elements weighted 17/23; (d)
importance weights of A-273 (45 % elements beside the trap high, 25 %
middle, 5 % elements on the edge low). Also the rho form of (a).
Writes expected/we9_lrm.txt.
"""
from __future__ import annotations

import numpy as np

import common as c
from common import data, model
import lib_cfh as L
from homayoun.chapters import load
from homayoun.report import Report


def weighted_k(burnups, weights, kfun) -> float:
    w = np.asarray(weights, float)
    return float(np.sum(w * np.array([kfun(b) for b in burnups])) / w.sum())


# [start: solve]
def variants() -> list:
    fit = L.kinf_fit(*data.reg("ch14.lrm_settings")["fit_range_pct"])
    line = lambda b: fit["k0"] - fit["a"] * b          # k form, fitted line
    k_bol, k_eol = c.anl_keff("bol"), c.anl_keff("eol")
    iw = data.reg("ch14.importance_weights")
    by_class = {5.0: iw["low"], 25.0: iw["mid"], 45.0: iw["high"]}
    s = L.core_states(1.0)
    w_imp = [by_class[b] for b in s["bol"][:21]] + [iw["mid"]] * 4
    cases = [("a table, equal", s["w"], c.kinf_of_b),
             ("b line, equal", s["w"], line),
             ("c table, ctrl 17/23", L.core_states(c.control_fraction())["w"],
              c.kinf_of_b),
             ("d table, importance", w_imp, c.kinf_of_b)]
    out = []
    for name, w, kf in cases:
        kb = weighted_k(s["bol"], w, kf)
        ke = weighted_k(s["eol"], w, kf)
        p_nl = k_bol / kb
        out.append(dict(name=name, kb=kb, ke=ke, p_nl=p_nl, k=p_nl * ke,
                        swing=1e5 * (model.rho(k_bol) - model.rho(p_nl * ke))))
    return out, k_bol, k_eol
# [end: solve]


def leakage_drift() -> list:
    """P_NL = k core / k_inf of Chapter 10's two-group core, per burnup row."""
    c10, m10 = load(10, "common"), load(10, "model")
    rt, out = c10.trap_radius_one_position(), []
    for b in (10, 29, 48):
        f = c10.fuel(f"bu{b}")
        k = c10.hrr_solve(rt, fuel_mat=f)[1]["k"]
        out.append((b, m10.kinf(f), k, k / m10.kinf(f)))
    return out


def main():
    out, k_bol, k_eol = variants()
    r = Report()
    r.line("LRM prediction of the benchmark EOL core (leakage fitted at BOL)")
    r.kv("ANL keff BOL, EOL", f"{k_bol:.5f}, {k_eol:.5f}")
    r.kv("ANL swing", 1e5 * (model.rho(k_bol) - model.rho(k_eol)), ".0f",
         "pcm")
    rows = [[o["name"], o["kb"], o["p_nl"], o["k"], 1e5 * (o["k"] - k_eol),
             o["swing"]] for o in out]
    r.table(["variant", "<k>BOL", "P_NL", "k_EOL", "dk 1e-5", "swing"], rows,
            ["s", ".5f", ".5f", ".5f", "+.0f", ".0f"])
    p = L.core_states(1.0)
    rb = L.mean_rhoinf(p["bol"], p["w"])
    re_ = L.mean_rhoinf(p["eol"], p["w"])
    rho_eol = re_ - (rb - model.rho(k_bol))
    r.kv("rho form (a): predicted k_EOL", 1 / (1 - rho_eol), ".5f")
    r.kv("rho form (a): swing", 1e5 * (model.rho(k_bol) - rho_eol), ".0f",
         "pcm")
    r.line()
    r.line("Does P_NL stay constant? Two-group core of Chapter 10")
    pn = leakage_drift()
    r.table(["B %", "k_inf", "k core", "P_NL"], pn, ["d", ".5f", ".5f", ".5f"])
    drift = [5 * (b[3] / a[3] - 1) / (b[0] - a[0]) for a, b in zip(pn, pn[1:])]
    r.kv("change of P_NL per 5 % burnup", ", ".join(f"{100 * d:.3f}" for d in drift), "", "%")
    r.kv("needed by ANL (BOL to EOL)",
         100 * ((k_eol / out[0]["ke"]) / out[0]["p_nl"] - 1), ".3f", "%")
    r.save("companion/ch14/expected/we9_lrm.txt")


if __name__ == "__main__":
    main()
