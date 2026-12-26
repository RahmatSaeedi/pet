"""Lesson sec-ch30-d-efficiency: efficiency calibration from certified
sources, generalised least squares and interpolation.

    python companion/ch30/l_d_efficiency.py
"""
import math

import numpy as np

import calib as k
import common as c
import model as m
from common import Report, write_csv


def main() -> None:
    rep = Report()
    rows = k.calibration_record()
    rep.line("Calibration record (teaching data): eps = N / (A I t)")
    tab = [[r["src"], r["E"], r["I"] * 100, r["A_now"], r["N"], r["eps"],
            r["u_stat"] * 100] for r in rows]
    rep.table(["source", "E keV", "I %", "A Bq", "N", "eps", "u_N %"], tab,
              ["s", ".1f", ".2f", ".0f", ".0f", ".5f", ".2f"])
    r0 = rows[0]
    rep.line()
    rep.line("Hand check of the first row")
    rep.kv("A I t", r0["A_now"] * r0["I"] * r0["t"], ".1f")
    rep.kv("eps = N / (A I t)", r0["eps"], ".5f")
    rep.kv("1/sqrt(N)", r0["u_stat"], ".5f")
    rep.line()
    rep.line("Polynomial degree in ln E: chi2 and degrees of freedom")
    fits = {}
    out = []
    for deg in (1, 2, 3, 4, 5):
        f = k.fit_efficiency(rows, deg)
        fits[deg] = f
        out.append([deg, f["chi2"], f["dof"], f["chi2"] / f["dof"]])
    rep.table(["degree", "chi2", "dof", "chi2/dof"], out,
              ["d", ".1f", "d", ".2f"])
    rep.line()
    f = fits[4]
    rep.line("Interpolation to the campus lines (degree 4)")
    t = []
    for e in (140.511, 208.366, 378.504, 511.0, 739.5, 909.15, 1077.34):
        eps, u = k.eps_fit(f, e)
        tr = k.eps_true(e)
        t.append([e, eps, u * 100, tr, (eps / tr - 1) * 100,
                  (eps / tr - 1) / u])
    rep.table(["E keV", "eps_fit", "u %", "eps_true", "dev %", "dev/u"], t,
              [".2f", ".5f", ".2f", ".5f", ".2f", ".2f"])
    rep.line()
    rep.line("Extrapolation outside 59.5 - 1332.5 keV (degree 4)")
    t = []
    for e in (30.0, 45.0, 59.5409, 1332.492, 1600.0, 2000.0, 3000.0):
        eps, u = k.eps_fit(f, e)
        tr = k.eps_true(e)
        t.append([e, eps, u * 100, tr, (eps / tr - 1) * 100])
    rep.table(["E keV", "eps_fit", "u %", "eps_true", "dev %"], t,
              [".1f", ".5f", ".2f", ".5f", ".1f"])
    rep.line()
    # covariance of ln eps at two energies: correlation
    x1, x2 = math.log(511.0 / f["e0"]), math.log(739.5 / f["e0"])
    v1 = np.array([x1 ** j for j in range(5)])
    v2 = np.array([x2 ** j for j in range(5)])
    cv = v1 @ f["cov"] @ v2
    rep.kv("corr of ln eps(511), ln eps(739.5)",
           cv / math.sqrt((v1 @ f["cov"] @ v1) * (v2 @ f["cov"] @ v2)), ".3f")
    rep.save("companion/ch30/expected/l_d_efficiency.txt")
    es = np.geomspace(40, 1500, 120)
    ee = [k.eps_fit(f, float(e)) for e in es]
    write_csv("diagrams/data/ch30-efficiency.csv",
              ["E", "fit", "lo", "hi", "true"],
              [[float(e), a, a * (1 - 2 * u), a * (1 + 2 * u), k.eps_true(float(e))]
               for e, (a, u) in zip(es, ee)])
    write_csv("diagrams/data/ch30-eff-points.csv", ["E", "eps", "u"],
              [[r["E"], r["eps"], r["eps"] * r["u_stat"]] for r in rows])


if __name__ == "__main__":
    main()
