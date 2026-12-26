r"""Chapter 69, second ways: the money column of the puzzle and the contingency without a single random number,
and the test that separates the SHAPE of a task's duration from its mean and spread.

What is computed: (1) P(ten envelopes suffice) as an integral over the common cause, where the sum of the ten
items for a FIXED cause is found by adding their distributions numerically; (2) the contingency by the same
road, six lines and eight risks; (3) Chapter 62's network with a lognormal for every task that has the mean and
the standard deviation of the PERT (and of the triangular) task.  (1) and (2) share the inputs and the model
with the simulations, not the method.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch69/l_second.py"""
import math
import os
import sys

import numpy as np
from scipy import stats

import common as c

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # other chapters hold an l_sched too
import l_cost as lc
import l_eighty as pz
import l_sched as ls
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN


# [start: convolve]
def cells(med, sd, h, n, p=1.0):
    """Probability of each cell k h (k = 0..n-1) for med*exp(sd*Z), present with probability p, else zero."""
    edge = (np.arange(n) + 0.5) * h
    F = stats.norm.cdf(np.log(edge / med) / sd)
    w = np.diff(np.concatenate([[0.0], F])) * p
    w[0] += 1.0 - p
    return w


def add_up(parts):
    """Distribution of a sum of independent parts (cells of one width), by fast Fourier transform."""
    n = len(parts[0])
    f = np.ones(n + 1, complex)
    for w in parts:
        f = f * np.fft.rfft(w, 2 * n)
    return np.cumsum(np.fft.irfft(f, 2 * n)[:n])
# [end: convolve]


GRID = np.linspace(-6.5, 6.5, 261)                          # the common cause
WEIGHT = stats.norm.pdf(GRID) * (GRID[1] - GRID[0])


def money(rho, k=pz.K, sd=pz.SG, p=pz.PB, h=0.002, n=2 ** 16):
    """P(total <= budget): for a given cause the k items are independent and equal, scaled by exp(sd sqrt(rho) g)."""
    budget = k * math.exp(sd * m.Phiinv(p))
    if rho >= 1.0:
        return p
    F = add_up([cells(1.0, sd * math.sqrt(1 - rho), h, n)] * k)
    x = (np.arange(n) + 0.5) * h
    if rho == 0.0:
        return float(np.interp(budget, x, F))
    return float((np.interp(budget * np.exp(-sd * math.sqrt(rho) * GRID), x, F) * WEIGHT).sum())


def contingency(levels, risks=True, h=0.005, n=2 ** 14):
    """Quantiles of six correlated lines (with the two mark-ups) and the independent risks, over the base estimate."""
    rho, base, x = c.UNC["rho_base"], lc.roll["base"], (np.arange(n) + 0.5) * h
    reg = [cells(med, sd, h, n, p) for _, p, med, sd in c.RSK["register"]] if risks else []
    tot = np.zeros(n)
    for g, w in zip(GRID[::4], WEIGHT[::4] * 4):
        lines = [cells(v * lc.MULT * math.exp(s * math.sqrt(rho) * g), s * math.sqrt(1 - rho), h, n)
                 for v, s in zip(lc.MEDS, lc.SDS)]
        tot += w * add_up(lines + reg)
    return [float(np.interp(p, tot, x)) - base for p in levels]


# [start: twin]
def twin(fam, seed, n=ls.N):
    """The network with a LOGNORMAL for each task that has the mean and the sd of its `fam` twin."""
    rng, cols = np.random.default_rng(seed), []
    for nm in ls.NAMES:
        a, mo, b = [v * ls.NET.dur[ls.NET.idx[nm]] for v in ls.CLS[ls.TC[nm]]]
        if fam == "tri":
            mean, var = m.tri_mean(a, mo, b), m.tri_var(a, mo, b)
        else:                                   # the scaled beta that l_sched really draws, not ((b - a)/6)^2
            mean = m.pert_mean(a, mo, b)
            var = (mean - a) * (b - mean) / 7.0
        s2 = math.log(1.0 + var / mean ** 2)
        cols.append(mean * np.exp(-0.5 * s2 + math.sqrt(s2) * rng.standard_normal(n)))
    return ls.NET.lengths(np.column_stack(cols))[0]
# [end: twin]


def main():
    r = Report()
    r.line("Second way for the money of the puzzle: no random numbers")
    r.line("(sum of the ten items for a fixed cause by convolution, then the")
    r.line("integral over the cause), against the simulation of l_eighty")
    rows, mon = [], {}
    for rho in pz.P["rho_grid"]:
        a, b = money(rho), pz.base(rho)[0]
        mon[rho] = a
        rows.append([f"{rho:.1f}", a, b, b - a, pz.se(a, pz.N)])
    r.table(["rho", "integral", "simulation", "difference", "se"], rows, ["", ".4f", ".4f", "+.4f", ".4f"])
    r.kv("rho 0.3 with cells half as wide", money(.3, h=.001, n=2 ** 17), ".6f")
    r.kv("   and as above", mon[.3], ".6f")
    r.line()
    lv = (.5, .6, .7, .8, .9)
    q, q0 = contingency(lv), contingency(lv, risks=False)
    r.line("Second way for the contingency (Mcu)")
    r.table(["level", "lines and risks", "lines only", "risks add"], [[f"{p:.1f}", a, b, a - b] for p, a, b in zip(lv, q, q0)],
            ["", ".3f", ".3f", ".3f"])
    r.kv("0.8 with cells half as wide", contingency((.8,), h=.0025, n=2 ** 15)[0], ".4f")
    r.line()
    r.line("Is it the SHAPE of a task's duration?  Same mean and sd, lognormal")
    tw, rows = {}, []
    for i, fam in enumerate(("pert", "tri")):
        L, T = ls.fams[fam][1], twin(fam, ls.SEED + 200 + i)
        for name, X in ((fam, L), (fam + ", lognormal twin", T)):
            pp = float((X <= ls.DUE).mean())
            rows.append([name, float(X.mean()), pp, math.sqrt(pp * (1 - pp) / len(X)), m.quantile_batches(X, .8, ls.NB)[0]])
        tw[fam] = rows[-1]
    r.table(["each task", "mean d", "P(<= 422)", "se", "P80 d"], rows, ["", ".1f", ".5f", ".5f", ".1f"])
    if MAIN:
        r.save(c.out("l_second"))
        c.publish(sec_money_03=mon[.3], sec_money_0=mon[0.0], sec_contin_p80=q[3], sec_contin_lines_p80=q0[3],
                  twin_p80_pert=tw["pert"][4], twin_p80_tri=tw["tri"][4], twin_p_pert=tw["pert"][2], twin_p_tri=tw["tri"][2],
                  dist_p80_pert=m.quantile_batches(ls.fams["pert"][1], .8, ls.NB)[0], dist_p80_tri=m.quantile_batches(ls.fams["tri"][1], .8, ls.NB)[0])


if __name__ == "__main__":
    main()
