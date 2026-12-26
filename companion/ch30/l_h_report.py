"""Lesson sec-ch30-h-report: effective degrees of freedom (Welch-Satterthwaite)
and Student t, the comparison of two methods (normalised difference with and
without correlation) and a Monte Carlo check of the linear budget.

    python companion/ch30/l_h_report.py
"""
import copy
import math

import numpy as np

import calib as k
import common as c
import l_h_hpge as hp
import model as m
from common import Report

SAVE = "companion/ch30/expected/l_h_report.txt"


def dof_case(rows: list[dict], dof: dict[str, float]) -> tuple[float, float, float, float]:
    r = k.combine(rows)
    d = [dof.get(x["key"], math.inf) for x in rows]
    nu = m.welch_satterthwaite(r["uc"], r["cont"], d)
    t = m.t_factor(nu)
    return r["uc"], nu, t, t * r["uc"]


def main() -> None:
    rep = Report()
    # ---- degrees of freedom
    base = k.dc_budget("F-18")
    rep.line("Welch-Satterthwaite: dose-calibrator budget (F-18)")
    uc, nu, t, u = dof_case(base, {"repeat": 4.0})
    rep.kv("A) 5 readings: u_c", uc * 100, ".4f", "%")
    rep.kv("   nu_eff", nu, ".3e")
    rep.kv("   t(95.45 %), U = t u_c", t, ".4f")
    rep.kv("   U", u * 100, ".4f", "%")
    few = copy.deepcopy(base)
    few[0]["u"] = c.t30("assay_inputs")["repeat_rel"] / math.sqrt(3.0)
    few[0]["cu"] = few[0]["u"]
    uc2, nu2, t2, u2 = dof_case(few, {"repeat": 2.0, "set": 8.0})
    rep.kv("B) 3 readings (same scatter), set judged nu=8: u_c", uc2 * 100, ".4f", "%")
    rep.kv("   nu_eff", nu2, ".2f")
    rep.kv("   t(95.45 %), U = t u_c", t2, ".4f")
    rep.kv("   U", u2 * 100, ".4f", "%")
    rep.line("   nu =          2      5     10     30    inf")
    rep.line("   t(95.45 %) " + "".join(f"{m.t_factor(v):7.3f}" for v in (2.0, 5.0, 10.0, 30.0, 1e9)))
    rep.line()
    # ---- two methods, Lu-177
    dc = k.combine(k.dc_budget("Lu-177"))
    rec = k.calibration_record()
    fit = k.fit_efficiency(rec)
    cr = hp.count_record(fit)
    eps, _ = k.eps_fit(fit, hp.E2)
    ig = c.gamma_I("Lu-177", hp.E2)
    rows = k.hpge_budget(fit, hp.E2, cr["net"], cr["u"], (hp.E2, ig, 0.04 / 10.41),
                         c.lam_s("Lu-177"), 0.0, cr["t"])
    hg = k.combine(rows)
    a_hp = cr["net"] / (eps * ig * cr["t"])
    a_dc = 5.095e5
    u_dc, u_hp = dc["uc"] * a_dc, hg["uc"] * a_hp
    rep.line("Two methods, one Lu-177 source (teaching results; not quoted in the chapter)")
    rep.kv("dose calibrator A_dc", a_dc, ".4e", "Bq")
    rep.kv("  u_c(A_dc)", u_dc, ".3e", "Bq")
    rep.kv("  relative u_c", dc["uc"] * 100, ".3f", "%")
    rep.kv("HPGe A_hp", a_hp, ".4e", "Bq")
    rep.kv("  u_c(A_hp)", u_hp, ".3e", "Bq")
    rep.kv("  relative u_c", hg["uc"] * 100, ".3f", "%")
    rep.kv("difference A_dc - A_hp", a_dc - a_hp, ".3e", "Bq")
    rep.kv("  as % of A_hp", (a_dc - a_hp) / a_hp * 100, ".3f", "%")
    rep.kv("sqrt(u1^2 + u2^2)", math.hypot(u_dc, u_hp), ".3e", "Bq")
    for rho in (0.0, 0.3, 0.6):
        rep.kv(f"normalised difference, rho = {rho}", m.compare_en(a_dc, u_dc, a_hp, u_hp, rho), ".3f")
    rep.line()
    # ---- Monte Carlo
    rng = np.random.default_rng(3020)
    n = 400000
    rep.line("Monte Carlo (400000 draws), A/A0 for A = N/(eps I t)")
    for name, u_eps in (("eps 0.67 %", 0.0067), ("eps 20 %", 0.20)):
        u_other = math.sqrt(sum(x["cu"] ** 2 for i, x in enumerate(rows) if i != 1))
        nn = 1.0 + rng.normal(0.0, u_other, n)
        ee = 1.0 + rng.normal(0.0, u_eps, n)
        a = nn / ee
        uc_lin = math.hypot(u_other, u_eps)
        q = np.quantile(a, [0.025, 0.975])
        rep.line(name)
        rep.kv("  linear u_c", uc_lin * 100, ".3f", "%")
        rep.kv("  MC mean - 1", (a.mean() - 1) * 100, ".3f", "%")
        rep.kv("  MC standard deviation", a.std() * 100, ".3f", "%")
        rep.kv("  linear 1 - 2 u_c", (1 - 2 * uc_lin) * 100, ".2f", "%")
        rep.kv("  MC 2.5 % quantile", q[0] * 100, ".2f", "%")
        rep.kv("  MC 97.5 % quantile", q[1] * 100, ".2f", "%")
        rep.kv("  1 + 2 u_c", (1 + 2 * uc_lin) * 100, ".2f", "%")
    rep.save(SAVE)


if __name__ == "__main__":
    main()
