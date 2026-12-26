"""Lesson h-data: what incomplete catalogues and noisy magnitudes do to a, b and the rates.

Repeated synthetic catalogues (A-820) with two defects: events below M = 5.5 are recorded only
after year 50 (otherwise with probability 0.4), and every magnitude carries an error of sd 0.2.
The naive Aki-Utsu b with Mc = 4.5 is compared with Mc raised above the completeness magnitude."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m

Report = c.Report
CAT = c.CAT
MC_FULL, SIG_M, P_MISS = 5.5, 0.2, 0.6


def cat(rng, defects):
    n = int(rng.poisson(CAT["nu_true"] * CAT["years"]))
    mg = m.gr_sample(rng, n, CAT["b_true"], CAT["mc"] - CAT["dm"] / 2, CAT["mmax_true"])
    yr = rng.random(n) * CAT["years"]
    if defects:
        keep = (mg >= MC_FULL) | (yr > 50.0) | (rng.random(n) > P_MISS)
        mg, yr = mg[keep], yr[keep]
        mg = mg + SIG_M * rng.standard_normal(len(mg))
    mg = np.round(mg / CAT["dm"]) * CAT["dm"]
    return mg, yr


def main():
    r = Report()
    reps = 1000
    rng = np.random.default_rng(4212)
    r.line(f"{reps} catalogues of {CAT['years']:.0f} a; truth b = {CAT['b_true']}, nu(>=4.5) = {CAT['nu_true']}/a")
    r.line(f"defects: events below M {MC_FULL} missed with prob {P_MISS} before year 50; magnitude error sd {SIG_M}")
    rows = []
    out = {}
    for label, defects, mc in (("clean", False, 4.5), ("defects, Mc 4.5", True, 4.5), ("defects, Mc 5.0", True, 5.0),
                               ("defects, Mc 5.5", True, 5.5), ("defects, Mc 6.0", True, 6.0)):
        bs, nus, n_ = [], [], []
        for _ in range(reps):
            mg, yr = cat(rng, defects)
            sel = mg[mg >= mc - 1e-9]
            if len(sel) < 10:
                continue
            b = math.log10(math.e) / (sel.mean() - (mc - CAT["dm"] / 2))
            bs.append(b)
            nus.append(len(sel) / CAT["years"])
            n_.append(len(sel))
        bs, nus = np.array(bs), np.array(nus)
        # rate extrapolated to M 6.5 from the fitted (nu_c, b)
        nu65 = nus * np.exp(-m.beta_of_b(bs) * (6.5 - mc))
        rows.append([label, np.mean(n_), bs.mean(), bs.std(ddof=1), nu65.mean(), nu65.std(ddof=1) / nu65.mean(), len(bs)])
        out[label] = rows[-1][1:]
    bt = m.beta_of_b(CAT["b_true"])
    d = CAT["mmax_true"] - CAT["mc"] + CAT["dm"] / 2
    nu_true65 = CAT["nu_true"] * (math.exp(-bt * (6.5 - CAT["mc"])) - math.exp(-bt * d)) / (1 - math.exp(-bt * d))
    r.table(["case", "mean N", "mean b", "sd b", "nu(6.5)", "rel sd", "kept"], rows, ["s", ".1f", ".4f", ".4f", ".5f", ".3f", "d"])
    r.line(f"true nu(>=6.5) = {nu_true65:.5f} per year (truncated law)")
    r.line("a bias is judged against the sd: bias/sd of b in each case")
    r.line("  " + ", ".join(f"{row[0]}: {(row[2] - CAT['b_true']) / row[3]:+.2f}" for row in rows))
    c.publish(data_rows=[[float(v) for v in row[1:]] for row in rows], data_nu65_true=nu_true65, data_reps=reps)
    r.save(c.out("l_data"))


if __name__ == "__main__":
    main()
