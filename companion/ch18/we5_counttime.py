"""WE 18-5 (M): counting time for a target precision with background, and
the decision threshold and detection limit of the chosen plan
(eq-ch18-split, eq-ch18-time, eq-ch18-lc, eq-ch18-ld).

    python companion/ch18/we5_counttime.py
"""
import math

import numpy as np

from common import Report, model, save, t18


def main() -> None:
    rep = Report()
    cs = t18("counting_stats")
    rg, rb, ut = cs["rate_gross_cps"], cs["rate_bkg_cps"], cs["target_rel_unc"]
    ka, kb = cs["k_alpha"], cs["k_beta"]
    rn = rg - rb
    rows = []
    for u in (0.03, 0.02, 0.01, 0.005):
        tot, tg, tb = model.time_for_precision(rg, rb, u)
        rows.append([u * 100, tg, tb, tot])
    rep.line(f"R_g = {rg:g} 1/s, R_b = {rb:g} 1/s, optimal split")
    rep.table(["target %", "t_g s", "t_b s", "T s"], rows, [".1f", ".1f", ".1f", ".1f"])
    rep.line()
    tot, tg, tb = model.time_for_precision(rg, rb, ut)
    tg_r, tb_r = math.ceil(tg / 60) * 60, math.ceil(tb / 60) * 60
    r, u = model.net_rate(rg * tg_r, tg_r, rb * tb_r, tb_r)
    rep.line("Plan rounded up to whole minutes")
    rep.kv("t_g", tg_r, ".0f", "s")
    rep.kv("t_b", tb_r, ".0f", "s")
    rep.kv("expected relative uncertainty", u / r * 100, ".4f", "%")
    # Monte Carlo check of the plan
    rng = np.random.default_rng(1815)
    n = 200000
    ng = rng.poisson(rg * tg_r, n)
    nb = rng.poisson(rb * tb_r, n)
    rnet = ng / tg_r - nb / tb_r
    rep.kv("Monte Carlo spread of R_n", float(rnet.std() / rnet.mean() * 100), ".4f", "%")
    rep.line()
    # characteristic limits of the same plan
    b = rb * tg_r
    ratio = tg_r / tb_r
    lc, ld = model.currie_limits(b, ratio, ka, kb)
    rep.line("Decision threshold and detection limit of this plan")
    rep.kv("background counts in t_g, B", b, ".1f")
    rep.kv("t_g / t_b", ratio, ".4f")
    rep.kv("sigma0 = sqrt(B (1 + t_g/t_b))", math.sqrt(b * (1 + ratio)), ".2f", "counts")
    rep.kv("L_C", lc, ".2f", "counts")
    rep.kv("L_D", ld, ".2f", "counts")
    rep.kv("L_C as a net rate", lc / tg_r, ".4f", "1/s")
    rep.kv("L_D as a net rate", ld / tg_r, ".4f", "1/s")
    rep.kv("net rate of the sample / L_D rate", rn / (ld / tg_r), ".1f")
    save(rep, "we5_counttime")


if __name__ == "__main__":
    main()
