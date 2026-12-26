"""Chapter 2 lesson (sec-ch02-i-measure): the NEMA sensitivity measurement
with aluminium sleeves, on SYNTHETIC data (A-030, tag c).

A line source inside j nested sleeves (wall 1.25 mm each, five sleeves, as
described for an NU 2-2018 evaluation) gives R_j = R_0 exp(-2 mu X_j), X_j =
accumulated wall thickness (each photon of a pair crosses the wall once). The
program draws Poisson counts (plus 1 % extra scatter of the rates), fits a
straight line to ln R_j against X_j by least squares, and reads R_0 (the
attenuation-free rate) and mu (compared with the NIST value).
"""
from __future__ import annotations

import math

import numpy as np

import model
import photons
from inputs import data
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    n_sl, wall_mm, _ = data.reg("pet_materials.nema_sleeves")
    r1, t_acq, extra, seed = data.reg("teach02.sleeve_measurement")
    mu = photons.mu_rho_511("Al") * data.reg("materials06.density_Al")
    x = np.array([j * wall_mm / 10.0 for j in range(1, int(n_sl) + 1)])  # cm
    r0_true = r1 / math.exp(-2.0 * mu * x[0])
    rng = np.random.default_rng(int(seed))
    mean = r0_true * np.exp(-2.0 * mu * x)
    counts = rng.poisson(mean * t_acq * (1 + extra * rng.normal(size=x.size)))
    rate = counts / t_acq
    a, b = model.fit_line(x, np.log(rate))
    wgt = counts.astype(float)              # 1/Var(ln R) = N (Poisson)
    sw, sx, sy = wgt.sum(), (wgt * x).sum(), (wgt * np.log(rate)).sum()
    sxx, sxy = (wgt * x * x).sum(), (wgt * x * np.log(rate)).sum()
    bw = (sw * sxy - sx * sy) / (sw * sxx - sx * sx)
    aw = (sy - bw * sx) / sw
    return dict(mu=mu, x=x, rate=rate, r0_true=r0_true, r0_fit=math.exp(a),
                mu_fit=-b / 2.0, t_acq=t_acq, counts=counts,
                r0_w=math.exp(aw), mu_w=-bw / 2.0)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.kv("mu of aluminium at 511 keV", s["mu"], ".4f", "1/cm")
    r.kv("acquisition per sleeve", s["t_acq"], ".0f", "s")
    r.line()
    r.table(["sleeves", "X mm", "Q cps", "ln Q"],
            [[j + 1, 10 * xx, rr, math.log(rr)]
             for j, (xx, rr) in enumerate(zip(s["x"], s["rate"]))],
            ["d", ".2f", ".1f", ".4f"])
    r.line()
    r.kv("fitted Q_0 (no sleeve)", s["r0_fit"], ".1f", "cps")
    r.kv("true Q_0 of the synthetic data", s["r0_true"], ".1f", "cps")
    r.kv("fitted mu = -slope / 2", s["mu_fit"], ".4f", "1/cm")
    r.kv("first sleeve / fitted Q_0", s["rate"][0] / s["r0_fit"], ".4f")
    r.kv("counts first / last sleeve", f"{s['counts'][0]} / "
         f"{s['counts'][-1]}")
    r.kv("weighted fit (w = N): Q_0", s["r0_w"], ".1f", "cps")
    r.kv("weighted fit (w = N): mu", s["mu_w"], ".4f", "1/cm")
    r.line("synthetic data (teaching value), not a measurement")
    r.save("companion/ch02/expected/sleeves.txt")
    write_csv("diagrams/data/ch02-sleeves.csv", ["X", "lnR"],
              [[10 * xx, math.log(rr)] for xx, rr in zip(s["x"], s["rate"])])


if __name__ == "__main__":
    main()
