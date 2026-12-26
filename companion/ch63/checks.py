r"""Chapter 63 checks: one quantity by two routes, with what differs between them.  A sampled row prints the
number of samples and the standard error of the estimator it compares.  No row tests the invented inputs, and
no row compares with a measurement.  Reads expected/valid.json.  Raw strings only."""
import json
import math
import os
import random

import common as c
import l_config as cf
import l_graph as lg
import l_puzzle as pz
import model as m
from homayoun.report import Report, ROOT

V = json.load(open(os.path.join(ROOT, "companion", "ch63", "expected", "valid.json"), encoding="utf-8"))
METHOD, SAME = "method yes, model no", "no: one relation written twice"
rows = []


def add(key, first, second, indep, diff, n="", se=None):
    rows.append(dict(key=key, first=first, second=second, indep=indep, diff=diff, n=n, se=se, z=None if not se else diff / se))


# the puzzle: every fault and every reviewer drawn one by one
rnd = random.Random(6350)
runs, O = 20000, c.OPN


def one(kinds):
    left = 0
    for f in range(O["n_faults"]):
        btw = f < O["n_faults"] * O["q_between"]
        for k in kinds:
            pr = (O["p_between"] if btw else O["p_in"]) if k == "d" else (O["other_between"] if btw else O["other_in"])
            if rnd.random() < pr:
                break
        else:
            left += 1
    return left


for tag, kinds in (("left", "ddddd"), ("other", "dddddo"), ("swap", "ddddo")):
    x = [one(kinds) for _ in range(runs)]
    mean = sum(x) / runs
    se = math.sqrt(sum((v - mean) ** 2 for v in x) / (runs - 1) / runs)
    add("pz_" + tag, "sum of two powers", "faults drawn one by one", METHOD, 100 * pz.world()[tag] - mean, runs, se)

# rounds of correction, new faults drawn one by one
CL = c.CLO
runs, fin = 20000, []
for _ in range(runs):
    o = int(CL["R0"])
    for _ in range(5):
        f = sum(rnd.random() < CL["p_find"] for _ in range(o))
        o += sum(rnd.random() < CL["q_fix"] for _ in range(f)) - f
    fin.append(o)
mean = sum(fin) / runs
se = math.sqrt(sum((v - mean) ** 2 for v in fin) / (runs - 1) / runs)
add("closure5", "closed form", "rounds drawn one by one", METHOD, m.burndown(CL["R0"], CL["p_find"], CL["q_fix"], 5) - mean, runs, se)

# old copies: closed form against time lines
for tag, val in (("nc", V["doc_p"]), ("cap", V["doc_pcap"]), ("k4", V["doc_any4"])):
    add("stale_" + tag, "closed form", "time lines", METHOD, val - V["doc_ts_mean_" + tag], 20, V["doc_ts_se_" + tag])

# editions: listing all sets against building them upwards document by document
sets = [{}]
for it, nr in zip(cf.ITEMS, cf.NREV):
    sets = [{**s, it: e} for s in sets for e in range(1, nr + 1) if not m.misfits({**s, it: e}, cf.FITS)]
add("baseline", "all sets listed", "built up document by document", METHOD, V["bl_ok"] - len(sets))

# spread of a change: every subset of arrows against sampling
add("graph_mean", "all subsets of the arrows", "sampled spreads", METHOD, V["gr_mean"] - V["gr_mc"], c.GRF["mc_n"], V["gr_mc_se"])

# clash list: closed form against numerical integration
s = c.CLS["sigma_mm"] * math.sqrt(2)
h, a, b = 0.01, c.CLS["gap_from_mm"], 10.0
num = c.CLS["pairs_per_mm"] * h * sum(m.norm_cdf(-(a + (i + .5) * h) / s) for i in range(round((b - a) / h)))
add("clash10", "closed form", "numerical integral", METHOD, m.clash_list(c.CLS["pairs_per_mm"], a, c.CLS["gap_to_mm"], s, b)[2] - num)

# sum of tolerances: exact formula against convolution on a grid; and against the normal curve
add("tol_grid", "exact formula", "convolution on a grid of 0.01 mm", METHOD, V["tol_exact12"] - V["tol_grid12"])
add("tol_normal", "exact formula", "normal curve with the same deviation", "no: an approximation of the same model",
    V["tol_exact12"] - (1 - m.norm_cdf(12.0 / V["tol_sig"])))

# overlap of two sets of files: exact against exponential
add("merge", "exact count", "exponential", "no: an approximation of the same model", V["mg_exact"] - V["mg_approx"])

# smallest set of trials for ten options: published bound against a construction counted pair by pair
TT, kk = m.katona_tests(6)
assert kk == 10
add("pairs", "bound of Katona, Kleitman and Spencer (as cited, not opened)", "construction, pairs counted",
    "yes for six trials: a set was built", m.min_pairwise_tests(10) - (len(TT) if m.covered_t(TT, 10, 2) == 180 else 99))

if __name__ == "__main__":
    r = Report()
    r.line("Chapter 63 checks: first route minus second route")
    r.table(["key", "difference", "n", "se", "in se"], [[x["key"], x["diff"], str(x["n"]), "" if x["se"] is None else f"{x['se']:.2e}",
            "" if x["z"] is None else f"{x['z']:+.2f}"] for x in rows], ["", ".2e", "", "", ""])
    r.save(c.out("checks"))
    with open(os.path.join(ROOT, "companion", "ch63", "expected", "checks.json"), "w", encoding="utf-8", newline=c.NL) as fh:
        json.dump(rows, fh, indent=1, ensure_ascii=False)
        fh.write(c.NL)
