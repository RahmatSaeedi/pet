r"""Chapter 71 checks: every verification quoted in the lessons, each with what DIFFERS between the two routes
and ONE of the four independence labels.  Writes expected/checks.json (rows and unrounded values) and
expected/checks.txt.  Raw strings only.

The four labels: independent; consistency (one value from two equivalent algebras); re-run (the same
calculation by other code or in another chapter); same model, one route exact and the other an approximation
of it (a truncation, an expansion, a numerical evaluation, a sampling).  Rows that depend on a sample carry the
history count and the standard error of the estimator that is compared."""
import json
import math
import os

import numpy as np

import common as c
import model as m
from homayoun.report import Report, ROOT

MAIN = __name__ == "__main__"
c.WRITE = MAIN
V, rows = {}, []
EX = "same model, exact vs approximation"


def add(key, what, a, b, differs, indep, val, unit, extra=""):
    rows.append([key, what, a, b, differs, indep, val, unit, extra])
    V[key] = val


# the opening fleet capacity is read from the FIRST of two "scans per year" lines of Chapter 1's printed output (common.py)
assert c.FLEET_CAP == 4500.0, f"Chapter 1's first 'scans per year' line is no longer the 4500 fleet capacity: {c.FLEET_CAP}"
S, lost, cost, ref = c.W3.score_matrix()
w = np.array(c.W_BASE)
d = m.diff_vector(S, 1, 2)
burden, reach = [3, 4, 5], [2, 6]

# 1 closed form B - C
lhs = float(d @ w)
rhs = 4.0 * (float(w[burden].sum()) - float(w[reach].sum()))
add("closed", "B minus C total at base", "sum of w_j d_j over seven criteria", "4 (W burden - W reach)",
    "SHARED: the same scores and the same weights. What it TESTS is that the difference vector really is 0, 0, -4, +4, +4, +4, -4, "
    "so that the seven-term sum collapses to two group sums. A score that was not exactly 4 away would show here.",
    "consistency", lhs - rhs, "", extra=f"values {lhs:.12g} and {rhs:.12g}")

# 2 flip: shift the weight by the computed amount and the totals tie
f = m.flip_mass(d, w)
w2 = w.copy()
imax, imin = int(np.argmax(d)), int(np.argmin(d))
w2[imax] -= f
w2[imin] += f
tot = m.totals(S, w2)
add("flip", "B minus C after moving the flip weight", "weights moved by D / (d max - d min)", "totals recomputed from the moved weights",
    "SHARED: the same scores; the weights are the only change. What it TESTS is the closed form for the flip distance: if "
    "the formula were wrong the totals would not tie.", "consistency", float(tot[1] - tot[2]), "")

# 3 Dirichlet: normal approximation against the EXACT beta closed form (the sampled value is then compared with the exact one)
N = int(c.A("weight_families")["dirichlet_n"])
alpha = c.CONC * w
mean, sd = m.dirichlet_linear_moments(alpha, d)
p_norm = m.Phi(mean / sd)
p_exact = m.p_group_exceeds(c.CONC * float(w[burden].sum()), c.CONC * float(w[reach].sum()))
p_mc, se = m.dirichlet_p_positive(alpha, d, N, int(c.A("weight_families")["dirichlet_seed"]))
add("dir_norm", "P(B beats C), Dirichlet c = 50", "normal approximation with the exact mean and sd of d.w",
    "exact: 1 - I(1/2; 0.32c, 0.26c), the beta law of W_burden / (W_burden + W_reach)",
    "SAME MODEL: both are the probability that d.W exceeds zero under the same Dirichlet. DIFFERS: the first replaces the law of "
    "d.W by a normal one of equal mean and variance; the second is the exact beta law, which holds because every B-C score difference "
    "is 0, +4 or -4. Neither is a sample, so the gap is the normal approximation alone, with no sampling noise in it.",
    EX, p_norm - p_exact, "", extra=f"sampled value {p_mc:.4f}, n {N}, se {se:.5f}: {(p_mc - p_exact) / se:+.2f} se from exact")

# 4 two seeds of the sampler
p_mc2, se2 = m.dirichlet_p_positive(alpha, d, N, 91)
add("dir_seed", "P(B beats C), two seeds", "seed A", "seed B",
    "SHARED: the same model, the same code and the same n. Only the seed differs, so this is a noise check, not a validation.",
    "re-run", p_mc - p_mc2, "", extra=f"difference over its se {(p_mc - p_mc2) / math.hypot(se, se2):.2f}")

# 5 break-even against Chapter 69's published key
life, capex, fixed, var = c.COSTS["lifetime_a"], c.COSTS["capex_M"], c.COSTS["fixed_opex_M"], c.COSTS["variable_per_dose"]
be = m.breakeven_doses(capex["A"], fixed["A"], var["A"], life["A"], capex["B"], fixed["B"], var["B"], life["B"], c.RATES["ch5"])
k69 = c.ho(69, "money.breakeven_doses_A_vs_B.at_rate_ch5")
add("breakeven", "break-even volume of A against B at the Chapter 5 rate", "this chapter's formula", "Chapter 69 published key",
    "DIFFERS: another file and another implementation of the capital recovery factor. SHARED: Chapter 5's capex, fixed cost, variable "
    "cost and life, and the same algebra. It shows that two programs agree, not that the formula is right.", "re-run", be - k69, "doses", extra=f"values {be:.9g} and {k69:.9g}")

# 6 per dose equal at the break-even
a_pd = m.cost_per_dose(capex["A"], fixed["A"], var["A"], be, c.RATES["ch5"], life["A"])
b_pd = m.cost_per_dose(capex["B"], fixed["B"], var["B"], be, c.RATES["ch5"], life["B"])
add("tie", "A minus B per dose at the break-even", "A at the break-even volume", "B at the break-even volume",
    "SHARED: the same inputs and the same function. What it TESTS is that the break-even solves the equation it was meant to solve, "
    "by putting it back into the two costs.", "consistency", a_pd - b_pd, "cu/dose")

# 7 Chapter 5's lost patients against this chapter's
w2p = {k: v for k, _, _, v in c.W2.solve()[2]}
la = m.lost_per_year(m.two_with_ccf(c.AVAIL["regional_supplier"], c.BETA), float(c.C5.fdg_need_per_year()) / c.WORK_DAYS, c.WORK_DAYS)
add("lost", "patients lost a year, option A", "this chapter's two-source formula", "Chapter 5 program (we2)",
    "DIFFERS: the beta-factor formula is written here from the unavailability, there by Chapter 5's model function. SHARED: the "
    "availability, beta and the demand.", "re-run", la - w2p["2 identical suppliers, CCF"], "patients/a")

# 8 CCF closed form against the Chapter 5 function
e8 = m.two_with_ccf(c.AVAIL["regional_supplier"], c.BETA) - c.M5.identical_with_ccf(c.AVAIL["regional_supplier"], 2, c.BETA)
add("ccf", "availability of two suppliers with common cause", "U = ((1-b)U1)^2 + b U1", "Chapter 5 model function",
    "SHARED: one model, one beta. Two codings of the same formula; it catches a typing slip, nothing about the physics.",
    "re-run", e8, "")

# 9 the reactor weekly tie
a_s = c.SUPPLIER_WEEK
a_pair = m.two_with_ccf(a_s, c.BETA)
thr = m.reactor_weekly_threshold(a_s, a_pair)
add("thr", "availability of reactor plus one supplier at the threshold", "parallel rule at the threshold",
    "two suppliers with common cause",
    "SHARED: the same weekly supplier availability. What it TESTS is the inverse: that the threshold put back into the parallel rule "
    "returns the pair's availability.", "consistency", m.parallel([thr, a_s]) - a_pair, "")

# 10 breadth count against Chapter 5's judgement
routes = c.R7.ROUTES
nb, listed = m.own_count(routes, ["cyclotron"])
nc, _ = m.own_count(routes, ["cyclotron", "reactor"])
add("breadth", "breadth score of option B", "10 x routes counted / products listed", "Chapter 5 judged score for B (A-084)",
    "DIFFERS: a count over a record against a number an author wrote down. SHARED: the author's knowledge of which products belong on "
    "the list and which routes exist, so it is independent in method and not in knowledge. It reproduces B to 0.25 and C exactly.",
    "independent", 10.0 * nb / listed - float(S[1, 2]), "score points", extra=f"C: {10.0 * nc / listed - float(S[2, 2]):.2f}")

# 11 PET-share slope
reactor_ann = capex["C"] * 1e6 * m.crf(c.RATES["ch5"], life["C"]) + fixed["C"] * 1e6
vol = c.VOLUMES["catchment"]
s = 0.05
direct = m.cost_per_dose(capex["B"], fixed["B"], var["B"], vol, c.RATES["ch5"], life["B"]) + s * reactor_ann / vol
full = (capex["B"] * 1e6 * m.crf(c.RATES["ch5"], life["B"]) + fixed["B"] * 1e6 + s * reactor_ann) / vol + var["B"]
add("share", "C per dose at share 0.05", "B per dose plus share x (increment / volume)", "all annual costs added, then divided by the volume",
    "SHARED: the same costs. Two orders of the same additions; it TESTS that the allocation is linear in the share, which the sweep relies on.",
    "consistency", direct - full, "cu/dose")

# 12 Chapter 69 whole-reactor row against this chapter's at its volume
inc4310 = reactor_ann / 4310.0 + var["C"]
add("row69", "C row, whole reactor on FDG, Chapter 5 rate", "this chapter at Chapter 69's volume 4310", "Chapter 69 printed 8816.15",
    "DIFFERS: another file; SHARED: the increment, the variable cost and the volume 4310, so the 1 cu gap to the 4309.5 value is the volume alone.",
    "re-run", inc4310 - c.C69_WHOLE_REACTOR_PER_DOSE, "cu/dose", extra=f"at 4309.5 the value is {reactor_ann / vol + var['C']:.2f}")

# 13 the puzzle: the share of all weightings that put the cyclotron first, integration against sampling
import l_puzzle as pz  # noqa: E402
c.WRITE = MAIN
n13 = 1_000_000
p13 = float(pz.first_share(pz.uniform(n13, 7, np.random.default_rng(71091)) @ S.T)[1])
e13 = pz.exact_cyclotron()
se13 = math.sqrt(e13 * (1 - e13) / n13)
V["share_se"] = se13
add("share_exact", "share of all weightings with the cyclotron first", "one million sampled weightings", "integration, no random numbers",
    "SAME MODEL: every weighting equally likely, Chapter 5's scores. DIFFERS: the second route writes the two conditions as inequalities between "
    "independent exponentials and integrates them, so it also tests the two conditions themselves.", EX, p13 - e13, "", extra=f"n {n13}, se {se13:.6f}")

# 14 the largest lead: linear programme over the weights against the best mixture of the two other options
lead_lp = pz.best_lead(S, 1)[0]
ts = np.linspace(0, 1, 200001)
gap = np.max(S[1][None, :] - (ts[:, None] * S[0] + (1 - ts[:, None]) * S[2]), axis=1)
add("lead_mix", "largest lead of the cyclotron over both others", "linear programme over the weights", "smallest worst shortfall of a mixture of the two others",
    "DIFFERS: the first searches the weights, the second never uses a weight and searches the mixtures. SHARED: the scores. The two agree because of the "
    "theorem of the lesson on lines, so the row tests that theorem on this table.", "consistency", lead_lp - float(gap.min()), "score points",
    extra=f"mixture share of buying {float(ts[gap.argmin()]):.3f}")

if MAIN:
    r = Report()
    r.line("Chapter 71 checks (value is the difference between the two routes)")
    r.table(["key", "label", "difference"], [[x[0], x[5][:18], x[6]] for x in rows], ["", "", ".3e"])
    r.save(c.out("checks"))
    with open(os.path.join(ROOT, "companion", "ch71", "expected", "checks.json"), "w", encoding="utf-8", newline=chr(10)) as fh:
        json.dump({"rows": rows, "values": V}, fh, ensure_ascii=False, indent=1)
        fh.write(chr(10))
