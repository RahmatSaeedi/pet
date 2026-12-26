"""WE 8-5 (N): Monte Carlo slowing down versus age theory.

Neutrons start at a point with energies sampled from the U-235 thermal
fission spectrum (Ch 6) and are followed collision by collision down to the
cut-off 0.625 eV in an infinite moderator: free stationary nuclei,
isotropic scattering in the CM frame, ENDF/B-VIII.0 elastic cross sections,
no absorption. <r^2>/6 at the cut-off is the "age" the simulation measures;
age theory gives tau from D/(xi Sigma_s). Also the radial distribution in
water against the Gaussian kernel of age theory.
"""
from __future__ import annotations

import math

import numpy as np

from common import (MASS_RATIO, age_table, data, lamarsh, mean_age, moderator, model,
                    pfns, xs_func)
from homayoun.report import Report, write_csv

MODS = ["H2O", "D2O", "Be", "graphite"]


def sampler():
    E, chi = pfns()
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (chi[1:] + chi[:-1]) * np.diff(E))])
    cdf /= cdf[-1]
    return lambda rng, n: np.interp(rng.random(n), cdf, E)


def nuclide_list(comp):
    out = []
    for n, N in comp:
        f = xs_func(n)
        out.append((float(MASS_RATIO[n]), (lambda f_, N_: lambda e: N_ * model.BARN * f_(e))(f, N)))
    return out


# [start: solve]
def solve():
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    n = int(data.reg("slowing08.mc_histories"))
    rng = np.random.default_rng(int(data.reg("slowing08.mc_seed")))
    samp = sampler()
    rows, r2_water = [], None
    for m in MODS:
        comp = moderator(m)["nuclides"]
        r2, ncol = model.mc_slowing_down(rng, n, samp, nuclide_list(comp), Ec)
        tau_mc = r2.mean() / 6.0
        err = r2.std(ddof=1) / 6.0 / math.sqrt(n)
        tau_at = mean_age(comp, Ec, table=age_table(comp))
        tau_l = float(lamarsh("fast_group", m)["tau_cm2"])
        rows.append((m, tau_mc, err, tau_at, tau_l, tau_mc / tau_at,
                     ncol.mean()))
        if m == "H2O":
            r2_water = r2
    return Ec, n, rows, r2_water
# [end: solve]


def main():
    Ec, n, rows, r2w = solve()
    r = Report()
    r.line(f"{n} histories per moderator; fission spectrum -> {Ec:g} eV; cm^2")
    r.line()
    r.table(["moderator", "MC <r2>/6", "+-", "age theory", "Lamarsh", "MC/AT", "collisions"],
            [list(x) for x in rows], ["s", ".1f", ".1f", ".1f", ".0f", ".3f", ".1f"])
    rw = np.sqrt(r2w)
    tau_mc = rows[0][1]
    tau_at = rows[0][3]
    r.line()
    r0 = 2 * math.sqrt(6 * tau_at)
    r.kv("water: r0 = 2 sqrt(6 tau_AT)", r0, ".1f", "cm")
    r.kv("water: MC share of r > r0", float(np.mean(rw > r0)), ".4f")
    r.kv("water: Gaussian (tau_AT) share", gauss_tail(r0, tau_at), ".4f")
    r.save("companion/ch08/expected/we5_mc.txt")
    edges = np.linspace(0.0, 60.0, 61)
    h, _ = np.histogram(rw, bins=edges, density=True)
    mid = 0.5 * (edges[:-1] + edges[1:])
    write_csv("diagrams/data/ch08-mc-r2.csv", ["r", "mc", "gat", "gmc"],
              [[mid[i], h[i], radial(mid[i], tau_at), radial(mid[i], tau_mc)]
               for i in range(len(mid))])


def radial(r, tau):
    """Probability density of the distance r for the Gaussian age kernel."""
    return 4 * math.pi * r * r * math.exp(-r * r / (4 * tau)) / (4 * math.pi * tau) ** 1.5


def gauss_tail(r0, tau, n=4000):
    r = np.linspace(r0, r0 + 20 * math.sqrt(tau), n)
    return float(np.trapezoid([radial(x, tau) for x in r], r))


if __name__ == "__main__":
    main()
