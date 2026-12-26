"""Lesson sec-ch18-d-net: net rate with background, its uncertainty, the
optimal split of counting time and the total time for a target precision
(eq-ch18-net, eq-ch18-net-var, eq-ch18-split, eq-ch18-time).

    python companion/ch18/l_net.py
"""
import math

import numpy as np

from common import Report, csv, model, save, t18


def main() -> None:
    rep = Report()
    cs = t18("counting_stats")
    rg, rb, ut = cs["rate_gross_cps"], cs["rate_bkg_cps"], cs["target_rel_unc"]
    rn = rg - rb
    # one measurement of 100 s each
    ng, nb, tg, tb = rg * 100, rb * 100, 100.0, 100.0
    r, u = model.net_rate(ng, tg, nb, tb)
    rep.line("One measurement: 100 s gross and 100 s background")
    rep.kv("gross counts N_gr", ng, ".0f")
    rep.kv("background counts N_b", nb, ".0f")
    rep.kv("net rate R_n", r, ".3f", "1/s")
    rep.kv("standard uncertainty u(R_n)", u, ".4f", "1/s")
    rep.kv("relative uncertainty", u / r * 100, ".3f", "%")
    rep.line()
    # optimal split and total time
    k = model.optimal_split(rg, rb)
    tot, tgo, tbo = model.time_for_precision(rg, rb, ut)
    tot_eq = 2 * (rg + rb) / (ut * rn) ** 2
    t_known = rg / (ut * rn) ** 2
    rep.line(f"Target {ut*100:.1f} % on the net rate, R_g = {rg:g}, R_b = {rb:g} 1/s")
    rep.kv("optimal t_g/t_b = sqrt(R_g/R_b)", k, ".4f")
    rep.kv("total time, optimal split", tot, ".1f", "s")
    rep.kv("  of which gross t_g", tgo, ".1f", "s")
    rep.kv("  of which background t_b", tbo, ".1f", "s")
    rep.kv("total time, equal split", tot_eq, ".1f", "s")
    rep.kv("saving of the optimal split", (1 - tot / tot_eq) * 100, ".1f", "%")
    rep.kv("t_g if background known exactly", t_known, ".1f", "s")
    rep.line()
    # relative uncertainty vs the share of time given to the gross count
    rep.line("Relative uncertainty for T = 1000 s vs share x = t_g/T")
    rows, data_rows = [], []
    for x in np.linspace(0.05, 0.95, 181):
        tg_, tb_ = x * 1000.0, (1 - x) * 1000.0
        ur = math.sqrt(rg / tg_ + rb / tb_) / rn
        data_rows.append([float(x), ur * 100])
    for x in (0.3, 0.5, k / (1 + k), 0.8, 0.9):
        tg_, tb_ = x * 1000.0, (1 - x) * 1000.0
        rows.append([x, math.sqrt(rg / tg_ + rb / tb_) / rn * 100])
    rep.table(["x = t_g/T", "u_rel %"], rows, [".4f", ".4f"])
    csv("net", ["x", "u_rel_pct"], data_rows)
    rep.line()
    # how the needed time grows when the signal is weak
    rep.line("Total time for 1 % vs the signal-to-background ratio (R_b = 5)")
    rows = []
    for s in (100.0, 20.0, 4.0, 1.0, 0.25):
        rg2 = rb * (1 + s)
        t2, _, _ = model.time_for_precision(rg2, rb, ut)
        rows.append([s, rg2, t2])
    rep.table(["R_n/R_b", "R_g 1/s", "T s"], rows, [".2f", ".2f", ".4g"])
    save(rep, "l_net")


if __name__ == "__main__":
    main()
