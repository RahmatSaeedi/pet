"""Lesson sec-ch14-h-burnable and WE 14-10: burnable absorbers.

Two teaching absorbers with the same initial worth (A-272): B-10 spread
thinly (unshielded: exponential burnout) and a black Gd-157 layer of given
areal density. The layer absorbs the one-way current phi/4 on each face
with probability P(tau) = 1 - 2 E3(tau), tau = sigma n_s (Chapter 6's
isotropic-incidence result), so dn_s/dt = -(phi/2) P(tau). Thin limit:
P -> 2 tau and the homogeneous law returns. Thermal-group cross sections
by the A-260 rule; flux = ANL BOL core-average thermal group.
Writes expected/l_burnable.txt and diagrams/data/ch14-burnable.csv.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.special import expn

import common as c
from common import data, model
from homayoun.report import Report, write_csv

DAY = model.DAY


def p_abs(tau: float) -> float:
    """Absorption probability of a slab for isotropic incidence."""
    return 1.0 - 2.0 * float(expn(3, tau))


# [start: solve]
def layer_history(n_s0: float, sigma: float, phi: float, t_end: float,
                  dt: float):
    """Areal density n_s(t) of a black-to-grey layer, dn_s/dt =
    -(phi/2) P(sigma n_s), by RK4; returns t, n_s, P/P0."""
    def f(n):
        return -0.5 * phi * p_abs(sigma * max(n, 0.0))
    ts, ns = [0.0], [n_s0]
    n, t = n_s0, 0.0
    while t < t_end - 1e-9:
        k1 = f(n)
        k2 = f(n + 0.5 * dt * k1)
        k3 = f(n + 0.5 * dt * k2)
        k4 = f(n + dt * k3)
        n = max(n + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0, 0.0)
        t += dt
        ts.append(t)
        ns.append(n)
    p0 = p_abs(sigma * n_s0)
    ratio = [p_abs(sigma * x) / p0 for x in ns]
    return np.array(ts), np.array(ns), np.array(ratio)
# [end: solve]


def inputs() -> dict:
    ba = data.reg("ch14.burnable_absorber")
    phi = c.anl_flux("bol")[2]
    r3, r0, rg = c.ref_thermal()
    s_b10 = model.thermal_group_sigma(c.xs("B-10", "sigma_a"), 1.0, r3, r0, rg)
    s_gd = c.sigma_thermal("Gd-157")
    s_25 = c.anl_xs3()[2][0]
    return dict(ba=ba, phi=phi, s_b10=s_b10, s_gd=s_gd, s_25=s_25,
                rate_b10=s_b10 * model.BARN * phi,
                rate_gd=s_gd * model.BARN * phi,
                rate_25=s_25 * model.BARN * phi)


def main():
    s = inputs()
    ba = s["ba"]
    rho0 = ba["rho0_pcm"]
    n_s0 = ba["gd157_areal_cm2"]
    sig = s["s_gd"] * model.BARN
    r = Report()
    r.line("Burnable absorbers in the ANL BOL core-average thermal flux")
    r.kv("thermal-group flux phi", s["phi"], ".4e", "1/(cm2 s)")
    r.kv("sigma B-10 (thermal group)", s["s_b10"], ".1f", "b")
    r.kv("sigma Gd-157 (thermal group)", s["s_gd"], ".4e", "b")
    r.kv("sigma_a U-235 (thermal group, ANL)", s["s_25"], ".2f", "b")
    r.kv("burnout rate B-10 sigma phi", s["rate_b10"], ".4e", "1/s")
    r.kv("  e-folding time", 1 / s["rate_b10"] / DAY, ".1f", "d")
    r.kv("burnout rate Gd-157 (dilute)", s["rate_gd"], ".4e", "1/s")
    r.kv("  e-folding time (dilute)", 1 / s["rate_gd"] / DAY, ".2f", "d")
    for d in (2.0, 7.0, 10.0):
        r.kv(f"  dilute Gd-157 left after {d:.0f} d",
             100 * math.exp(-s["rate_gd"] * d * DAY), ".1f", "%")
    r.kv("U-235 thermal-group rate", s["rate_25"], ".4e", "1/s")
    r.kv("ratio B-10 / U-235 rates", s["rate_b10"] / s["rate_25"], ".2f")
    r.line()
    tau0 = sig * n_s0
    t_black = n_s0 / (0.5 * s["phi"])
    r.line("Gd-157 layer (areal density from the register)")
    r.kv("areal density n_s0", n_s0, ".3e", "1/cm2")
    r.kv("optical thickness tau0 = sigma n_s0", tau0, ".3f")
    r.kv("absorption probability P(tau0)", p_abs(tau0), ".5f")
    r.kv("black burn-through n_s0/(phi/2)", t_black / DAY, ".2f", "d")
    ts, ns, ratio = layer_history(n_s0, sig, s["phi"], ba["horizon_d"] * DAY,
                                  0.05 * DAY)
    i_half = int(np.searchsorted(-ratio, -0.5))
    i_1 = int(np.searchsorted(-ratio, -0.1))
    # one isolated black layer in the fuel: current D phi/(L + 2D) per face
    _, d2, _, sa2 = c.eir_row()[:4]
    ell = math.sqrt(d2 / sa2)
    j = d2 / (ell + 2 * d2)
    r.kv("single layer in the fuel: D2, L", f"{d2:.3f}, {ell:.2f}", "", "cm")
    r.kv("  current per face over phi (0.25 without depression)", j, ".3f")
    r.kv("  burn-through then longer by", 0.25 / j, ".2f")
    r.kv("worth falls to 50 % at", ts[i_half] / DAY, ".2f", "d")
    r.kv("worth falls to 10 % at", ts[i_1] / DAY, ".2f", "d")
    r.line()
    rows, csv = [], []
    for d in (0, 5, 10, 20, 30, 40, 50, 60):
        t = d * DAY
        hom = float(model.ba_homogeneous(rho0, s["rate_b10"], t))
        gd = rho0 * float(np.interp(t, ts, ratio))
        gd = gd if abs(gd) >= 0.5 else 0.0
        rows.append([d, hom, gd, float(np.interp(t, ts, ns)) / n_s0])
    r.line("Worth (pcm) of the two absorbers, same initial worth")
    r.table(["day", "B-10", "Gd layer", "n_s/n_s0"], rows,
            ["d", ".0f", ".0f", ".4f"])
    r.save("companion/ch14/expected/l_burnable.txt")
    for d in np.arange(0, ba["horizon_d"] + 0.1, 1.0):
        t = d * DAY
        csv.append([d, float(model.ba_homogeneous(rho0, s["rate_b10"], t)),
                    rho0 * float(np.interp(t, ts, ratio)),
                    float(model.ba_homogeneous(rho0, s["rate_gd"], t))])
    write_csv("diagrams/data/ch14-burnable.csv",
              ["day", "b10", "gdlayer", "gddilute"], csv)


if __name__ == "__main__":
    main()
