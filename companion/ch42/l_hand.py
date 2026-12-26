"""Lesson d-hazint: the hazard as a table of three magnitudes and two distances (A-833),
and lesson d-gmpe: the teaching ground-motion model beside a published one (A-834)."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m
from homayoun.report import write_csv

Report = c.Report
H = c.HAND
G = c.GM["pga"]


# [start: table]
def table(z, h=H, coef=G):
    """Rows (M, r, rate, P(r), median, P(Y>z), product);
    the hazard is the sum of the last column."""
    rows = []
    for mag, nu in zip(h["m"], h["nu"]):
        for r, pr in zip(h["r_km"], h["p_r"]):
            mu = float(m.gmpe_mu_ln(mag, r, coef))
            p = float(m.p_gt(z, mu, coef["sigma"]))
            rows.append((mag, r, nu, pr, math.exp(mu), p, nu * pr * p))
    return rows
# [end: table]


def main():
    r = Report()
    for z in (0.1, 0.2, 0.3, 0.4):
        rows = table(z)
        lam = sum(x[-1] for x in rows)
        if z == H["z_g"]:
            r.table(["M", "r [km]", "nu [1/a]", "P(r)", "median [g]", "e", "P(Y>z)", "product [1/a]"],
                    [[*x[:5], math.log(z / x[4]) / G["sigma"], *x[5:]] for x in rows], [".1f", ".0f", ".3f", ".1f", ".3f", "+.2f", ".4f", ".2e"])
        r.line(f"z = {z} g: sum = {lam:.3e} per year, one in {1 / lam:.0f} years")
        c.publish(**{f"hand_{int(z * 10)}": lam})
    r.line()
    rows = []
    for mag in (5.5, 6.5, 7.2):
        for d in (15.0, 40.0):
            rows.append([mag, d, math.exp(float(m.gmpe_mu_ln(mag, d, G))), math.exp(float(m.abs14_mu_ln(mag, d)))])
    r.table(["M", "r [km]", "teaching [g]", "published [g]"], rows, [".1f", ".0f", ".3f", ".3f"])
    r.line(f"sigma: teaching {G['sigma']}, published {m.ABS14['sigma']}")
    c.publish(hand_gm=[[float(v) for v in x] for x in rows])
    d = np.logspace(math.log10(2), 2, 40)
    write_csv(c.csv("gm2"), ["r", "own", "lo", "hi", "pub"],
              [[x, *(math.exp(float(m.gmpe_mu_ln(6.5, x, G)) + k * G["sigma"]) for k in (0, -1, 1)), math.exp(float(m.abs14_mu_ln(6.5, x)))] for x in d])
    r.save(c.out("l_hand"))


if __name__ == "__main__":
    main()
