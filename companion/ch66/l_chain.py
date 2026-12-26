r"""Lesson d-chain: the production chain as a Markov model with a shared repair crew (A-1301).
Units: R reactor and target, C cyclotron chain (Chapter 5, read by name), S processing module, T transport.
Two product lines: FDG = C and T in series; reactor product = R, S and T in series.  Raw strings only."""
import math
import random

import numpy as np

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
CH = c.CH
NAMES = ["R", "C", "S", "T"]
MTBF = [CH["reactor"]["mtbf_d"], c.CY_MTBF, CH["synthesis"]["mtbf_d"], CH["transport"]["mtbf_d"]]
MTTR = [CH["reactor"]["mttr_d"], c.CY_MTTR[1], CH["synthesis"]["mttr_d"], CH["transport"]["mttr_d"]]
LAM = [1.0 / x for x in MTBF]
MU = [1.0 / x for x in MTTR]
A_IND = [m.a_inherent(a, b) for a, b in zip(MTBF, MTTR)]
LINES = {"FDG (C,T)": [1, 3], "reactor product (R,S,T)": [0, 2, 3]}
FIRST_LONG = [0, 1, 2, 3]       # longest repair first
FIRST_SHORT = [3, 2, 1, 0]      # shortest repair first
r = Report()
r.line("Four repairable units, calendar days (A-1301; C read from Chapter 5)")
r.table(["unit", "MTBF d", "MTTR d", "A alone"], [[n, a, b, x] for n, a, b, x in zip(NAMES, MTBF, MTTR, A_IND)],
        ["", ".0f", ".1f", ".5f"])
r.line()
r.line("Independent units (as many crews as units): product of the A values")
for nm, us in LINES.items():
    r.kv(nm, math.prod(A_IND[i] for i in us), ".5f")
r.line()
# [start: solve]
def line_availability(crews, order):
    Q = m.chain_generator(LAM, MU, crews, order)       # 16 x 16 generator
    pi = m.steady(Q)                                   # pi Q = 0, sum pi = 1
    return {nm: m.avail_of(pi, us) for nm, us in LINES.items()}, pi
# [end: solve]
res = {}
rows = []
for cr in c.CH["crews"]:
    for lab, order in (("long first", FIRST_LONG), ("short first", FIRST_SHORT)):
        av, pi = line_availability(cr, order)
        res[(cr, lab)] = av
        rows.append([cr, lab] + [av[nm] for nm in LINES] + [m.avail_of(pi, [0, 1, 2, 3])])
r.table(["crews", "priority", "FDG", "reactor product", "all four up"], rows, ["", "", ".5f", ".5f", ".5f"])
r.line()
r.line("Total repair demand: sum over units of (MTTR/MTBF) / (1 + MTTR/MTBF)")
dem = sum((b / a) / (1 + b / a) for a, b in zip(MTBF, MTTR))
r.kv("mean number of failed units, independent", dem, ".5f")
Q = m.chain_generator(LAM, MU, 4, FIRST_LONG)
pi4 = m.steady(Q)
mean_failed = sum(p * bin(s).count("1") for s, p in enumerate(pi4))
r.kv("same, 16-state solve with 4 crews", mean_failed, ".5f")
r.kv("independent check: product, FDG", math.prod(A_IND[i] for i in LINES["FDG (C,T)"]), ".5f")
r.kv("16-state solve, 4 crews, FDG", res[(4, "long first")]["FDG (C,T)"], ".5f")
r.line()
r.line("Event simulation, one crew, long-repair first: batches of days")
# [start: joint]
def simulate_lines(crews, order, days, rng):
    """time fraction with all units of each line up, from the event list itself."""
    n = 4
    t, up = 0.0, [True] * n
    tl = {k: 0.0 for k in LINES}
    while t < days:
        failed = [i for i in order if not up[i]][:crews]
        ev = [(LAM[i], i, True) for i in range(n) if up[i]] + [(MU[i], i, False) for i in failed]
        tot = sum(x[0] for x in ev)
        dt = min(rng.expovariate(tot), days - t)
        for k, us in LINES.items():
            if all(up[i] for i in us):
                tl[k] += dt
        t += dt
        if t >= days:
            break
        u, acc = rng.random() * tot, 0.0
        for rate, i, failing in ev:
            acc += rate
            if u <= acc:
                up[i] = not failing
                break
    return {k: v / days for k, v in tl.items()}
# [end: joint]
NB, DAYS = 20, 40000.0
rnd = random.Random(c.CH["mc_seed"])
sims = [simulate_lines(1, FIRST_LONG, DAYS, rnd) for _ in range(NB)]
rows = []
simres = {}
for nm in LINES:
    xs = [s[nm] for s in sims]
    mean = sum(xs) / NB
    sd = math.sqrt(sum((x - mean) ** 2 for x in xs) / (NB - 1))
    se = sd / math.sqrt(NB)
    ex = res[(1, "long first")][nm]
    simres[nm] = (mean, se, ex)
    rows.append([nm, mean, se, ex, (mean - ex) / se])
r.table(["line", "simulated", "se of mean", "16-state", "diff/se"], rows, ["", ".5f", ".5f", ".5f", ".2f"])
r.kv("batches", NB)
r.kv("days per batch", DAYS, ".0f")
r.kv("total simulated days", NB * DAYS, ".0f")
if MAIN:
    r.save(c.out("l_chain"))
c.publish(chain_fdg_ind=math.prod(A_IND[i] for i in [1, 3]), chain_rp_ind=math.prod(A_IND[i] for i in [0, 2, 3]),
          chain_fdg_1=res[(1, "long first")]["FDG (C,T)"], chain_rp_1=res[(1, "long first")]["reactor product (R,S,T)"],
          chain_fdg_1s=res[(1, "short first")]["FDG (C,T)"], chain_rp_1s=res[(1, "short first")]["reactor product (R,S,T)"],
          chain_fdg_4=res[(4, "long first")]["FDG (C,T)"], chain_rp_4=res[(4, "long first")]["reactor product (R,S,T)"],
          chain_fdg_2=res[(2, "long first")]["FDG (C,T)"], chain_rp_2=res[(2, "long first")]["reactor product (R,S,T)"],
          chain_sim_fdg=simres["FDG (C,T)"][0], chain_sim_fdg_se=simres["FDG (C,T)"][1],
          chain_sim_rp=simres["reactor product (R,S,T)"][0], chain_sim_rp_se=simres["reactor product (R,S,T)"][1],
          chain_sim_batches=NB, chain_sim_days=DAYS)
