"""WE 6-6 (N): Monte Carlo of elastic slowing down in H, H2O, D2O and
graphite (free stationary targets, isotropic CM scattering, no absorption).
Compares the mean number of collisions with ln(E1/E2)/xi and the sampled
mean lethargy gain with xi."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv


def step_moments(a):
    """Mean and mean square of one lethargy step for mass ratio a."""
    al = m.alpha(a)
    if al < 1e-5:                       # hydrogen: exponential steps
        return 1.0, 2.0
    ln = math.log(al)
    return 1.0 + al * ln / (1.0 - al), (2.0 - al * (ln * ln - 2.0 * ln + 2.0)) / (1.0 - al)


def first_passage(a_list, w, length):
    """Expected count and spread of the count until the first step across the
    limit (renewal theory): n = L/xi + <du^2>/(2 xi^2)."""
    tot = sum(w)
    mo = [step_moments(a) for a in a_list]
    xi = sum(x * q[0] for x, q in zip(w, mo)) / tot
    m2 = sum(x * q[1] for x, q in zip(w, mo)) / tot
    sd = math.sqrt(m2 - xi * xi)
    return (length / xi + m2 / (2.0 * xi * xi), sd / xi * math.sqrt(length / xi), m2, sd)


# [start: solve]
def mixtures():
    """(name, [A_i], [Sigma_s shares]) with free-atom cross sections."""
    def share(comp):
        return [k * inp.xs(n, "sigma_s_free") for n, k in comp]
    return [("H", [inp.awr_of("H-1")], [1.0]),
            ("H2O", [inp.awr_of("H-1"), inp.awr_of("O-16")],
             share([("H-1", 2), ("O-16", 1)])),
            ("D2O", [inp.awr_of("H-2"), inp.awr_of("O-16")],
             share([("H-2", 2), ("O-16", 1)])),
            ("graphite", [inp.awr_of("C")], [1.0])]


def solve():
    e1 = inp.reg("slowing06.E_source_eV")
    e2 = inp.reg("slowing06.E_thermal_eV")
    n = int(inp.reg("slowing06.mc_histories"))
    seed = int(inp.reg("slowing06.mc_seed"))
    out = []
    for k, (name, a_list, w) in enumerate(mixtures()):
        res = m.slowing_down_mc(a_list, w, e1, e2, n, seed + k)
        xbar = m.xi_mixture([(m.xi(a), s) for a, s in zip(a_list, w)])
        c = res["collisions"]
        out.append(dict(name=name, xi=xbar, xi_mc=res["xi_mc"],
                        n_formula=m.collisions(e1, e2, xbar), n_mean=c.mean(),
                        n_sd=c.std(ddof=1),
                        n_se=c.std(ddof=1) / math.sqrt(n), c=c))
    return e1, e2, n, out
# [end: solve]


def main():
    e1, e2, n, out = solve()
    r = Report()
    r.line(f"{n} histories from {e1:.3g} eV until E < {e2:g} eV")
    r.line()
    r.table(["medium", "xi", "xi (MC)", "ln(E1/E2)/xi", "mean n", "sd n",
             "se mean"],
            [[x["name"], x["xi"], x["xi_mc"], x["n_formula"], x["n_mean"],
              x["n_sd"], x["n_se"]] for x in out],
            ["s", ".4f", ".4f", ".2f", ".2f", ".2f", ".3f"])
    h = out[0]
    r.line()
    r.kv("H: mean n minus formula", h["n_mean"] - h["n_formula"], ".2f")
    r.kv("H: 1 + ln(E1/E2) (first passage)", 1 + math.log(e1 / e2), ".2f")
    r.line()
    r.line("First-passage formula L/xi + <du^2>/(2 xi^2), no sampling")
    ln = math.log(e1 / e2)
    rows = []
    for (name, a_list, w), x in zip(mixtures(), out):
        nb, sn, m2, sd = first_passage(a_list, w, ln)
        rows.append([name, m2, sd, nb, sn, (x["n_mean"] - nb) / x["n_se"]])
    r.table(["medium", "<du2>", "sd step", "n pred", "sd pred", "(MC-pred)/se"],
            rows, ["s", ".4f", ".3f", ".2f", ".2f", "+.1f"])
    r.save("companion/ch06/expected/we6_mc_slowing.txt")
    w, g = out[1]["c"], out[3]["c"]
    bins = np.arange(0, 181, 2)
    hw, _ = np.histogram(w, bins)
    hg, _ = np.histogram(g, bins)
    write_csv("diagrams/data/ch06-mc-slowing.csv", ["n", "h2o", "graphite"],
              [[bins[i] + 1, hw[i] / w.size, hg[i] / g.size] for i in range(hw.size)],
              ".5g")


if __name__ == "__main__":
    main()
