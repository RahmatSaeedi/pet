r"""Lessons e-linear, e-flip, e-dirichlet, e-noise: the weighted comparison of Chapter 5 re-run on three weight
families, collapsed to its closed form, with the distance to each rank flip, the Dirichlet probability by the
normal approximation and by sampling, and the same with the judged scores perturbed.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch71/l_weights.py"""
import numpy as np

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN

# [start: scores]
S, lost, cost, ref = c.W3.score_matrix()           # Chapter 5's own score matrix, 3 options x 7 criteria
w_base = np.array(c.W_BASE)
A_ahp = c.M5.ahp_matrix_from_upper(c.data.reg("ahp.pairwise_upper"))
w_ahp, lam, ci = c.M5.ahp_weights(A_ahp)
w_eq = np.full(7, 1.0 / 7.0)
FAM = {"base": w_base, "ahp": w_ahp, "equal": w_eq}
# [end: scores]
crit = c.CRIT
r = Report()
r.line("Chapter 5 score matrix (0-10), read from its program")
r.table(["criterion", "A", "B", "C"], [[crit[j], S[0, j], S[1, j], S[2, j]] for j in range(7)], ["", ".2f", ".2f", ".2f"])
r.line()
r.table(["criterion", "base", "ahp", "equal"], [[crit[j], w_base[j], w_ahp[j], w_eq[j]] for j in range(7)], ["", ".4f", ".4f", ".4f"])
r.kv("AHP lambda max", lam, ".4f")
r.kv("AHP consistency index", ci, ".4f")
r.line()
rows = []
for name, w in FAM.items():
    t = m.totals(S, w)
    order = "".join(c.NAMES[i] for i in np.argsort(-t))
    rows.append([name, t[0], t[1], t[2], order])
r.line("weighted totals and order, by weight family")
r.table(["weights", "A", "B", "C", "order"], rows, ["", ".4f", ".4f", ".4f", ""])
r.line()
# ------------------------------------------------------------ closed form B - C
# [start: closed]
d_BC = m.diff_vector(S, 1, 2)
d_AB = m.diff_vector(S, 0, 1)
d_AC = m.diff_vector(S, 0, 2)
# [end: closed]
r.line("difference vector of scores, B minus C and A minus B")
r.table(["criterion", "B-C", "A-B", "A-C"], [[crit[j], d_BC[j], d_AB[j], d_AC[j]] for j in range(7)], ["", ".3f", ".3f", ".3f"])
r.line()
burden = [3, 4, 5]
reach = [2, 6]
rows = []
for name, w in FAM.items():
    wb, wr = float(w[burden].sum()), float(w[reach].sum())
    rows.append([name, wb, wr, wb - wr, float(d_BC @ w)])
r.line("B beats C when the burden weights outweigh the reach weights")
r.table(["weights", "W burden", "W reach", "diff", "B-C total"], rows, ["", ".4f", ".4f", ".4f", ".4f"])
dBC_range = float(d_BC.max() - d_BC.min())
r.kv("range of the B-C vector (d max - d min)", dBC_range, ".3f")
r.kv("distinct B-C values", int(np.unique(np.round(d_BC, 6)).size), "d")
r.line()
# flip distance: weight that must move from burden to reach (or the reverse) to tie
rows = []
flip = {}
for name, w in FAM.items():
    D = float(d_BC @ w)
    f = m.flip_mass(d_BC, w)
    flip[name] = f
    rows.append([name, D, f, f / float(w.sum())])
r.table(["weights", "B-C margin", "weight to move", "of total 1"], rows, ["", ".4f", ".4f", ".4f"])
r.line()
# A vs B and A vs C flips, same measure
rows = []
for name, w in FAM.items():
    rows.append([name, float(d_AB @ w), m.flip_mass(d_AB, w), float(d_AC @ w), m.flip_mass(d_AC, w)])
r.line("A against B and C: margin and weight to move")
r.table(["weights", "A-B", "move", "A-C", "move"], rows, ["", ".4f", ".4f", ".4f", ".4f"])
r.line()
# ------------------------------------------------------------ the same flip in SCORE points
# [start: scoreflip]
margin = float(d_BC @ w_base)
rows = []
for j in (2, 3, 4, 5, 6):
    rows.append([crit[j], w_base[j], margin / w_base[j]])
judged_all = [2, 3, 4, 5, 6]
adverse = margin - 2.0 * c.HALF * float(w_base[judged_all].sum())
favourable = margin + 2.0 * c.HALF * float(w_base[judged_all].sum())
# [end: scoreflip]
r.line("one judged score alone, shifted by x points, ties B and C")
r.table(["criterion", "weight", "x points"], rows, ["", ".2f", ".3f"])
r.kv("Chapter 5 half-width of a judged score", c.HALF, ".1f")
r.kv("weight on the five judged criteria", float(w_base[judged_all].sum()), ".2f")
r.kv("B-C margin, every judged score adverse by the half-width", adverse, ".4f")
r.kv("B-C margin, every judged score favourable", favourable, ".4f")
r.kv("a difference may move by up to 2 half-widths", 2.0 * c.HALF, ".1f")
r.kv("single shifts within 2 half-widths", sum(1 for rr in rows if rr[2] < 2.0 * c.HALF - 1e-12), "d")
r.line()
# ------------------------------------------------------------ Dirichlet spread
# [start: dirichlet]
rows = []
N = int(c.A("weight_families")["dirichlet_n"])
seed = int(c.A("weight_families")["dirichlet_seed"])
out = {}
for conc in (c.CONC, 10.0):
    alpha = conc * w_base
    mean, sd = m.dirichlet_linear_moments(alpha, d_BC)
    p_norm = m.Phi(mean / sd)
    p_mc, se = m.dirichlet_p_positive(alpha, d_BC, N, seed)
    p_exact = m.p_group_exceeds(conc * float(w_base[burden].sum()), conc * float(w_base[reach].sum()))
    out[conc] = (mean, sd, p_norm, p_mc, se, p_exact)
    rows.append([f"{conc:g}", mean, sd, mean / sd, p_norm, p_exact, p_mc, se, (p_mc - p_exact) / se])
# [end: dirichlet]
r.line("P(B beats C) when the weights are Dirichlet around the base weights")
r.table(["conc", "mean D", "sd D", "z", "normal", "exact", "MC P", "se", "MC-ex/se"], rows, ["", ".4f", ".4f", ".3f", ".4f", ".6f", ".4f", ".5f", ".2f"])
r.kv("exact P(B beats C), concentration 20 (an exercise value)", m.p_group_exceeds(20.0 * float(w_base[burden].sum()), 20.0 * float(w_base[reach].sum())), ".6f")
r.kv("normal minus exact, c = 50", out[c.CONC][2] - out[c.CONC][5], ".6f")
r.kv("normal minus exact, c = 10", out[10.0][2] - out[10.0][5], ".6f")
r.kv("samples", N, "d")
r.kv("seed", seed, "d")
r.line()
# the same on the AHP and equal centres at concentration 50
rows = []
for name, w in FAM.items():
    alpha = c.CONC * w
    mean, sd = m.dirichlet_linear_moments(alpha, d_BC)
    p_mc, se = m.dirichlet_p_positive(alpha, d_BC, N, seed)
    rows.append([name, mean, sd, m.Phi(mean / sd), p_mc])
r.line("same spread (c = 50) around each centre")
r.table(["centre", "mean D", "sd D", "normal P", "MC P"], rows, ["", ".4f", ".4f", ".4f", ".4f"])
r.line()
# defensible range: the central 90 % interval of the burden-minus-reach weight
mean50, sd50 = out[c.CONC][0], out[c.CONC][1]
half90 = 1.6449 * sd50 / dBC_range
# [start: pairs]
# each pair and each centre uses ITS OWN sd and ITS OWN range of d (A-1405: the half-width of that input's own spread)
Z90 = 1.6449
pair_rows = []
for lab, dv, fam in (("B-C", d_BC, "base"), ("B-C", d_BC, "ahp"), ("B-C", d_BC, "equal"), ("A-C", d_AC, "base"), ("A-B", d_AB, "base")):
    wv = FAM[fam]
    mu_, sd_ = m.dirichlet_linear_moments(c.CONC * wv, dv)
    rng_ = float(dv.max() - dv.min())
    flip_ = m.flip_mass(dv, wv)
    half_ = Z90 * sd_ / rng_
    pair_rows.append([lab, fam, flip_, sd_, half_, flip_ / half_, (mu_ / sd_) / Z90])
# [end: pairs]
r.line("flip distance over the half-width of that pair's OWN 90 percent interval")
r.table(["pair", "centre", "flip", "sd D", "half-width", "ratio", "z/1.6449"], pair_rows, ["", "", ".4f", ".4f", ".5f", ".4f", ".4f"])
r.kv("the B-C half-width used for every pair in the earlier draft", half90, ".5f")
r.kv("sd of D = d.w at c = 50", sd50, ".4f")
r.kv("weight-move that flips B-C at base", flip["base"], ".4f")
r.kv("90 % half-width of the weight move (1.645 sd / range)", half90, ".4f")
r.kv("flip distance over that half-width", flip["base"] / half90, ".3f")
r.kv("flip distance in sd of D (the z above)", out[c.CONC][0] / sd50, ".3f")
r.line()
# ------------------------------------------------------------ judged scores perturbed too
judged = [2, 3, 4, 5, 6]            # product_breadth ... strategic are judged scores in Chapter 5's matrix
Ns = int(c.A("weight_families")["score_noise_n"])
seed2 = int(c.A("weight_families")["score_noise_seed"])
rows = []
for conc in (c.CONC, 10.0):
    p, se = m.score_noise_p_positive(S, 1, 2, conc * w_base, judged, c.HALF, Ns, seed2)
    p_w2, se_w2 = m.dirichlet_p_positive(conc * w_base, d_BC, Ns, seed2)      # the SAME weight draws as the noise run (seed 7102)
    rows.append([f"{conc:g}", out[conc][5], p_w2, p, se, p - out[conc][5], (p - out[conc][5]) / se])
r.line("P(B beats C): weights only, then weights and judged scores (+-1)")
r.table(["conc", "exact", "wts seed 7102", "plus noise", "se", "shift", "shift/se"], rows, ["", ".6f", ".4f", ".4f", ".5f", ".4f", ".1f"])
r.kv("samples (both columns)", Ns, "d")
r.kv("seed of the weight draws in both columns", seed2, "d")
# who is first among all three, by sampling weights and scores
rng = np.random.default_rng(seed2)
W = rng.dirichlet(c.CONC * w_base, Ns)
Sn = np.tile(S, (Ns, 1, 1))
for j in judged:
    Sn[:, :, j] += rng.uniform(-c.HALF, c.HALF, (Ns, 3))
T = np.einsum("nij,nj->ni", Sn, W)
first_noise = np.bincount(T.argmax(axis=1), minlength=3) / Ns
T0 = W @ S.T
first_w = np.bincount(T0.argmax(axis=1), minlength=3) / Ns
r.line("P(first among all three), Dirichlet c = 50")
r.table(["", "A", "B", "C"], [["weights only"] + list(first_w), ["weights and scores"] + list(first_noise)], ["", ".4f", ".4f", ".4f"])
r.line()
# the must-have screen removes A: first among the feasible pair
r.kv("feasible pair B, C: P(B first)", out[c.CONC][3], ".4f")
if MAIN:
    r.save(c.out("l_weights"))
    c.publish(w_burden_base=float(w_base[burden].sum()), w_reach_base=float(w_base[reach].sum()),
              margin_BC_base=float(d_BC @ w_base), flip_BC_base=flip["base"], flip_BC_ahp=flip["ahp"], flip_BC_equal=flip["equal"],
              margin_BC_ahp=float(d_BC @ w_ahp), margin_BC_equal=float(d_BC @ w_eq),
              dir50_mean=out[c.CONC][0], dir50_sd=out[c.CONC][1], dir50_pnorm=out[c.CONC][2], dir50_pmc=out[c.CONC][3], dir50_se=out[c.CONC][4],
              dir10_mean=out[10.0][0], dir10_sd=out[10.0][1], dir10_pnorm=out[10.0][2], dir10_pmc=out[10.0][3], dir10_se=out[10.0][4],
              half90_move=half90, pair_ratio_BC_base=pair_rows[0][5], pair_ratio_BC_ahp=pair_rows[1][5], pair_ratio_BC_equal=pair_rows[2][5],
              pair_ratio_AC=pair_rows[3][5], pair_ratio_AB=pair_rows[4][5], pair_half_AC=pair_rows[3][4], pair_half_AB=pair_rows[4][4],
              dir50_pexact=out[c.CONC][5], dir10_pexact=out[10.0][5], dir20_pexact=m.p_group_exceeds(20.0 * float(w_base[burden].sum()), 20.0 * float(w_base[reach].sum())), p_BC_noise50=rows[0][3], p_BC_noise10=rows[1][3], p_BC_noise50_se=rows[0][4], p_BC_noise10_se=rows[1][4], p_BC_w2_50=rows[0][2], p_BC_w2_10=rows[1][2],
              firstA_w=float(first_w[0]), firstB_w=float(first_w[1]), firstC_w=float(first_w[2]),
              firstA_n=float(first_noise[0]), firstB_n=float(first_noise[1]), firstC_n=float(first_noise[2]),
              ahp_lambda=lam, ahp_ci=ci, score_adverse=adverse, score_favourable=favourable)
