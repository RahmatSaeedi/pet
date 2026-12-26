r"""Chapter 73, steps 1 and 2: capacity and need, reach, one availability with two faces, causes of lost slots."""
import math
import os
import re

import numpy as np

import common as c
import model as m
from homayoun.report import ROOT

SLOTS = c.CA["slots"]


def need_total():
    return sum(v for _, v in c._M1.epi_scans(c.POP, c._IN1.indications()))


def demand_medians():
    """medians of the yearly demand of Chapter 1 (its own 20 000 futures), read from its output"""
    out = {}
    with open(os.path.join(ROOT, "companion", "ch01", "expected", "we5_mc.txt"), encoding="utf-8") as fh:
        for ln in fh:
            t = re.match(r"\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s", ln)
            if t:
                out[int(t.group(1))] = int(t.group(3))
    return out


def cap_real():
    return (SLOTS - c.LOST60) * (1 - c.NO_SHOW)


def cap_with_product():
    """the same after the slots of days without product (sum of example 1) are taken off as well"""
    u, L = 1 - c.AVAIL5["onsite_cyclotron"], c.LOST60 / SLOTS
    return SLOTS * (1 - u) * (1 - L) * (1 - c.NO_SHOW)


def three_mornings(n_ren, mttr):
    """second meaning of a three-day outage: three production mornings in a row are lost. The repair starts at a
    uniform moment U before the next morning and has to last at least U + 2 days. Returns the chance per repair,
    the chance of at least one in a year, and a simulation of the latter."""
    q = math.exp(-2 / mttr) * mttr * (1 - math.exp(-1 / mttr))
    rng = np.random.default_rng(7374)
    Y = 200000
    k = rng.poisson(n_ren, Y)
    hit = rng.exponential(mttr, k.sum()) >= rng.random(k.sum()) + 2
    year = np.repeat(np.arange(Y), k)
    return q, 1 - math.exp(-n_ren * q), float((np.bincount(year[hit], minlength=Y) > 0).mean())


def reach(F):
    t = m.max_transit_min(c.T_F18, F, c.PROC["F-18"], c.WAIT_INJ)
    return t, m.reach_km(t, c.SPEED)


def spells():
    u = 1 - c.AVAIL5["onsite_cyclotron"]
    a, mttr = 1 - u, 1.2
    mtbf = mttr * a / u
    d = c.WORK_DAYS
    rng = np.random.default_rng(7373)
    Y = 20000
    ld, nd = m.simulate_longest_spell(rng, a, d, Y, "daily")
    lr, nr = m.simulate_longest_spell(rng, a, d, Y, "renewal", mttr)
    p3d, p3r = float((ld >= 3).mean()), float((lr >= 3).mean())
    n_ren = d / (mtbf + mttr)
    q = math.exp(-3 / mttr)
    return dict(u=u, a=a, mtbf=mtbf, mttr=mttr, days=u * d, n_daily=m.spells_daily(a, d)[0], n_ren=n_ren, mean_daily=1 / a,
                long_daily=ld.mean(), long_ren=lr.mean(), se_d=ld.std() / Y ** .5, se_r=lr.std() / Y ** .5, p3d=p3d, p3r=p3r, q=q,
                p3d_hand=d * a * u ** 3, p3r_hand=1 - math.exp(-n_ren * q), nd=nd.mean(), nr=nr.mean(), Y=Y,
                sd_nr=nr.std(), differ4=float((np.abs(nr[::2] - nr[1::2]) >= 4).mean()))


if __name__ == "__main__":
    R = c.Rep()
    R.line("Need, demand and capacity (scans a year)")
    D = demand_medians()
    R.kv("need of Chapter 1, FDG only", c.NEED_FDG, ".1f").kv("need of Chapter 1, all tracers", need_total(), ".1f")
    R.kv("every slot of two scanners", SLOTS, "d").kv("slots lost to scanners (Ch 60)", c.LOST60, ".1f").kv("no-show", c.NO_SHOW, ".2f")
    C = cap_real()
    R.kv("patients that can be scanned", C, ".1f").kv("over the need, all tracers", C / need_total(), ".3f")
    C2 = cap_with_product()
    R.kv("same, days without product off too", C2, ".1f").kv("over the need, all tracers ", C2 / need_total(), ".3f")
    R.table(["year", "demand", "scanned", "added to the list"], [[str(y), D[y], min(D[y], C), max(0, D[y] - C)] for y in sorted(D)], ["", "d", ".0f", ".0f"])
    R.kv("days of waiting added in year 6", (D[6] - C) / C * 365, ".1f", "d")
    R.line().line("Reach of fluorine-18")
    for F in c.OVERFILL:
        t, km = reach(F)
        R.kv(f"factor {F:g}: window, road, distance", f"{c.T_F18 * math.log2(F):.1f} min, {t:.1f} min, {km:.1f} km", width=40)
    for k, (km, t, _n) in c.HOSP.items():
        R.kv(f"hospital {k}", f"{km:g} km, {t:g} min, {60 * km / t:.0f} km/h, factor {m.decay_factor(t + c.PROC['F-18'] + c.WAIT_INJ, c.T_F18):.2f}", width=40)
    s = spells()
    R.line().line("One availability, two kinds of year")
    for k, v in s.items():
        R.kv(k, v, ".5g")
    q, a, b = three_mornings(s["n_ren"], s["mttr"])
    R.kv("three production mornings lost", f"{q:.4f} per repair; a year {a:.3f}, simulated {b:.3f}", width=34)
    R.line().line("Lost slots and their causes")
    for y in ("year_1", "year_2"):
        q = c.CA[y]
        P, S, B = q["product"], q["scanner"], q["both"]
        R.kv(y, f"total {P + S + B}; product {P + B}, scanner {S + B}, both {B}; saved by a second source {P}, by a scanner without failures {S}, by both {P + S + B}", width=8)
    R.save(c.out("l_supply"))
