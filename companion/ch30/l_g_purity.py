"""Lesson sec-ch30-g-purity: ratio versus share, and referring a late
measurement back to the reference time (Lu-177m in Lu-177).

    python companion/ch30/l_g_purity.py
"""
import math

import numpy as np

import common as c
from common import Report, model, save


def main() -> None:
    rep = Report()
    rep.line("Impurity ratio rho = A_i/A_p and share f_i = A_i/(A_i + A_p)")
    rows = [[r, model.share_from_ratio(r), 100 * model.share_from_ratio(r),
             100 * (model.share_from_ratio(r) - r) / r] for r in
            (1e-6, 2e-4, 1e-2, 0.1, 1.0, 10.0)]
    rep.table(["rho", "f_i", "f_i %", "(f_i-rho)/rho %"], rows,
              [".1e", ".6g", ".4g", ".4f"])
    rep.line()
    # one vial, one impurity: from a stated share to the ratio and back
    f_in = 0.02
    rho_in = model.ratio_from_share(f_in)
    rep.line("One impurity: f_i = 0.02 of the total activity")
    rep.kv("rho = f_i/(1 - f_i)", rho_in, ".6f")
    rep.kv("rho above f_i (base f_i)", (rho_in / f_in - 1) * 100, ".3f", "%")
    rep.kv("f_i below rho (base rho)", (f_in / rho_in - 1) * 100, ".3f", "%")
    # two impurities: ratios add, shares do not
    r1, r2 = 2e-4, 3e-4
    rep.line()
    rep.line("Two impurities against the same product activity")
    rep.kv("rho_tot = rho_1 + rho_2", r1 + r2, ".4e")
    rep.kv("f_tot = rho_tot/(1+rho_tot)", model.share_from_ratio(r1 + r2), ".6e")
    rep.kv("f_1 + f_2 (separate shares)",
           model.share_from_ratio(r1) + model.share_from_ratio(r2), ".6e")
    rep.kv("f_1 + f_2 above f_tot (base f_tot)",
           ((model.share_from_ratio(r1) + model.share_from_ratio(r2))
            / model.share_from_ratio(r1 + r2) - 1) * 100, ".4f", "%")
    # where the first-order share fails
    rep.line()
    rep.line("Second-order check: f_i = rho (1 - rho + rho^2 - ...)")
    for r in (0.01, 0.1):
        rep.kv(f"rho = {r}: exact f_i",
               model.share_from_ratio(r), ".6f")
        rep.kv(f"rho = {r}: first order rho(1-rho)", r * (1 - r), ".6f")
    rep.line()
    # refer a measurement at t after the reference time back to the reference
    d = "d"
    tp = c.data.half_life("Lu-177", d)
    ti = c.data.half_life("Lu-177m", d)
    utp = float(c.data.nuc("Lu-177")["half_life"]["unc"])
    uti = float(c.data.nuc("Lu-177m")["half_life"]["unc"])
    lp, li = math.log(2) / tp, math.log(2) / ti
    ulp, uli = lp * utp / tp, li * uti / ti
    t = 14.0
    ut = 15.0 / 1440.0                    # 15 min in days
    rho_t = 8.1e-4                        # measured ratio at t (teaching)
    u_rel = 0.05                          # measurement, relative (teaching)
    rho0 = rho_t * math.exp(-(lp - li) * t)
    c_meas = u_rel
    c_time = (lp - li) * ut
    c_data = t * math.hypot(ulp, uli)
    tot = math.sqrt(c_meas ** 2 + c_time ** 2 + c_data ** 2)
    rep.line(f"Lu-177m/Lu-177 measured at t = {t:.0f} d after the reference")
    rep.kv("lambda_p, lambda_i", f"{lp:.6f}, {li:.6f}", "", "1/d")
    rep.kv("rho(t) measured", rho_t, ".2e")
    rep.kv("rho(0) = rho(t) exp(-(lp-li) t)", rho0, ".3e")
    rep.kv("growth factor over t", math.exp((lp - li) * t), ".3f")
    rep.table(["term", "relative u"], [
        ["measurement of rho(t)", c_meas],
        ["time of the two points (15 min)", c_time],
        ["half-lives of both nuclides", c_data],
        ["combined (quadrature)", tot]], ["s", ".5f"])
    rep.kv("share of variance: measurement", c_meas ** 2 / tot ** 2, ".5f")
    rep.kv("share of variance: time", c_time ** 2 / tot ** 2, ".7f")
    rep.kv("share of variance: half-lives", c_data ** 2 / tot ** 2, ".7f")
    save(rep, "l_g_purity")


if __name__ == "__main__":
    main()
