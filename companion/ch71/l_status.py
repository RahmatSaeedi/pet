r"""Lesson h-status: which of Chapter 5's seven criteria the later chapters let the book MEASURE for each option,
which it can COUNT, and which stay judged.  The breadth count is tested against Chapter 5's judged breadth
scores (4, 6, 10).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch71/l_status.py"""
import numpy as np

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN

routes = c.R7.ROUTES
S, lost, cost, ref = c.W3.score_matrix()
r = Report()
r.line("Product routes on the provisional list (Chapter 5 route record)")
rows = []
for p, v in routes.items():
    if v[0]:
        rows.append([p, "yes" if m.has_route(v[1], "cyclotron") else "-", "yes" if m.has_route(v[1], "reactor") else "-"])
r.table(["product", "cyclotron route", "reactor route"], rows, ["", "", ""])
r.line()
# [start: breadth]
listed = m.own_count(routes, ["cyclotron"])[1]
own_B = m.own_count(routes, ["cyclotron"])[0]
own_C = m.own_count(routes, ["cyclotron", "reactor"])[0]
score_B, score_C = 10.0 * own_B / listed, 10.0 * own_C / listed
# [end: breadth]
rows = [["A", "not counted", S[0, 2]], ["B", score_B, S[1, 2]], ["C", score_C, S[2, 2]]]
r.table(["option", "counted score", "Chapter 5 judged"], rows, ["", ".2f", ".2f"])
r.kv("products on the list", listed, "d")
r.kv("B can make, own routes", own_B, "d")
r.kv("C can make, own routes", own_C, "d")
r.kv("B counted minus judged", score_B - S[1, 2], ".2f")
r.kv("C counted minus judged", score_C - S[2, 2], ".2f")
r.line()
# the effect of replacing B's and C's judged breadth by the count on the B-C margin
w = np.array(c.W_BASE)
S2 = S.copy()
S2[1, 2], S2[2, 2] = score_B, score_C
d_old = m.diff_vector(S, 1, 2)
d_new = m.diff_vector(S2, 1, 2)
r.kv("B-C breadth difference, judged", d_old[2], ".2f")
r.kv("B-C breadth difference, counted", d_new[2], ".2f")
r.kv("B-C margin at base, judged", float(d_old @ w), ".4f")
r.kv("B-C margin at base, counted", float(d_new @ w), ".4f")
r.kv("weight to move, judged", m.flip_mass(d_old, w), ".4f")
r.kv("weight to move, counted", m.flip_mass(d_new, w), ".4f")
r.line()
# the reliability and cost scores are MEASURED: their B-C difference is exactly zero
r.kv("B-C difference on reliability", float(d_old[0]), ".3f")
r.kv("B-C difference on cost per dose", float(d_old[1]), ".3f")
r.line()
# what the cost criterion would be if a share of the reactor were charged
unit = c.W5.solve()[2] / c.W5.solve()[0]
rows = []
for s in list(c.A("pet_share_grid")):
    cst = [cost[0], cost[1], cost[1] + s * unit]
    sc = c.M5.cost_score(cst)
    S3 = S.copy()
    S3[:, 1] = sc
    d3 = m.diff_vector(S3, 1, 2)
    t = m.totals(S3, w)
    rows.append([s, sc[2], t[0], t[1], t[2], float(d3 @ w), "".join(c.NAMES[i] for i in np.argsort(-t))])
r.line("a PET share s of the reactor in the cost criterion, base weights")
r.table(["s", "C cost score", "A", "B", "C", "B-C", "order"], rows, ["", ".3f", ".3f", ".3f", ".3f", ".3f", ""])
rows_s01 = rows[-1]
# ------------------------------------------------------------ lifecycle burden: the book DOES hold a cyclotron number (Chapter 59)
# [start: burden]
D59 = "companion/ch59/expected/l_decom.txt"
x_cyc = c.ho(59, "decom.removal_depth_ordinary_no_wait_envelope_cm")                    # cm, all nuclides together (sum rule, flux x 1)
A_act = c.read_kv(D59, "inner surface walls + roof") * c.read_kv(D59, "active fraction (teaching)")   # m2
rho_c = c.ho(59, "vault.concrete_mass_t") / c.ho(59, "vault.concrete_volume_m3")         # t/m3
V_cyc = A_act * x_cyc / 100.0
M_cyc = rho_c * V_cyc
T_cyc = c.read_kv(D59, "sum rule, flux x 1: years of waiting to zero")             # all nuclides together, as the depth above
V_rea = c.ho(68, "waste.container_volume_total_m3.shutdown")
M_rea = c.ho(68, "waste.mass_total_t.shutdown")
T_rea = c.ho(68, "clock.grid.years_to_gamma_class_C")
head = [M_cyc / M_rea, V_cyc / V_rea, T_cyc / T_rea]                  # cyclotron over reactor ALONE (not B against C)
campus = [M_cyc + M_rea, V_cyc + V_rea, max(T_cyc, T_rea)]            # option C holds the cyclotron AND the reactor
r_BC = [M_cyc / campus[0], V_cyc / campus[1], T_cyc / campus[2]]       # burden of B over burden of C
r_geo = float(np.prod(r_BC) ** (1.0 / 3.0))
sB = float(S[1, 3])
d_judged = float(S[1, 3] - S[2, 3])
d_anchor = [sB * (1.0 - r) for r in r_BC]                              # B keeps the judged 6; C = 6 x ratio
d_anchor_geo = sB * (1.0 - r_geo)
d_recip = [10.0 * (1.0 - r) for r in r_BC]                             # best of the two = 10
# [end: burden]
w4 = float(c.W_BASE[3])
margin_judged = float(d_old @ w)
def margin_at(dv):
    return margin_judged + w4 * (dv - d_judged)
d_tie = d_judged - margin_judged / w4
r.line("Lifecycle burden: Chapter 59 cyclotron vault, Chapter 68 reactor")
r.table(["quantity", "cyc 59", "reactor 68", "cyc/reactor", "C = both", "B / C"],
        [["volume m3", V_cyc, V_rea, head[1], campus[1], r_BC[1]],
         ["mass t", M_cyc, M_rea, head[0], campus[0], r_BC[0]],
         ["years", T_cyc, T_rea, head[2], campus[2], r_BC[2]]],
        ["", ".2f", ".2f", ".3f", ".2f", ".3f"])
r.kv("active area (96 m2 x 0.5)", A_act, ".1f", "m2")
r.kv("concrete density, Ch 59 mass over volume", rho_c, ".3f", "t/m3")
r.kv("geometric mean of the three B / C ratios", r_geo, ".4f")
r.line()
rows = [["mass", d_anchor[0], d_recip[0], margin_at(d_anchor[0]), margin_at(d_recip[0])],
        ["volume", d_anchor[1], d_recip[1], margin_at(d_anchor[1]), margin_at(d_recip[1])],
        ["years", d_anchor[2], d_recip[2], margin_at(d_anchor[2]), margin_at(d_recip[2])],
        ["geometric mean", d_anchor_geo, 10.0 * (1.0 - r_geo), margin_at(d_anchor_geo), margin_at(10.0 * (1.0 - r_geo))]]
r.line("d (B minus C, burden) from the ratios, two rules, and the margin")
r.table(["basis", "d (B=6)", "d (best=10)", "margin (B=6)", "margin (10)"], rows, ["", ".3f", ".3f", ".4f", ".4f"])
r.kv("Ch 5 judged d (6 against 2)", d_judged, ".2f")
r.kv("d at which B and C tie, base weights", d_tie, ".3f")
r.kv("margin at the Chapter 5 judged d", margin_judged, ".4f")
r.line()
# what the reading "B against the reactor alone" would have said (it is the WRONG comparison: C also holds the cyclotron)
rows = [["mass", head[0], sB * (1.0 - head[0]), margin_at(sB * (1.0 - head[0]))],
        ["volume", head[1], sB * (1.0 - head[1]), margin_at(sB * (1.0 - head[1]))],
        ["years", head[2], sB * (1.0 - head[2]), margin_at(sB * (1.0 - head[2]))]]
r.line("NOT B against C: the cyclotron against the reactor alone")
r.table(["basis", "cyc/reactor", "d if C = reactor", "margin"], rows, ["", ".3f", ".3f", ".4f"])
r.line()
# the measured burden case, alone and together with the counted breadth
S4 = S.copy()
S4[2, 3] = sB * r_geo
d_meas = m.diff_vector(S4, 1, 2)
S5 = S4.copy()
S5[1, 2], S5[2, 2] = score_B, score_C
d_both = m.diff_vector(S5, 1, 2)
N_ = int(c.A("weight_families")["dirichlet_n"])
seed_ = int(c.A("weight_families")["dirichlet_seed"])
rows_p = []
for lab, dv in (("Ch 5 judged", d_old), ("burden meas.", d_meas), ("burden+breadth", d_both)):
    row = [lab, float(dv @ w), m.flip_mass(dv, w)]
    for conc in (c.CONC, 10.0):
        mean_, sd_ = m.dirichlet_linear_moments(conc * w, dv)
        pmc_, se_ = m.dirichlet_p_positive(conc * w, dv, N_, seed_)
        row += [m.Phi(mean_ / sd_), pmc_]
    rows_p.append(row)
r.line("margin, weight to move and P(B beats C), normal and sampled")
r.table(["case", "margin", "move", "N c50", "MC c50", "N c10", "MC c10"], rows_p, ["", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f"])
r.kv("samples", N_, "d")
r.kv("seed", seed_, "d")
r.line()
if MAIN:
    r.save(c.out("l_status"))
    c.publish(st_score_B=score_B, st_score_C=score_C, st_margin_counted=float(d_new @ w), st_flip_counted=m.flip_mass(d_new, w),
              st_cost_score_C_s01=float(rows_s01[1]), st_BC_s01=float(rows_s01[5]),
              bur_V_cyc=V_cyc, bur_M_cyc=M_cyc, bur_T_cyc=T_cyc, bur_ratio_mass=r_BC[0], bur_ratio_volume=r_BC[1], bur_ratio_years=r_BC[2],
              bur_head_mass=head[0], bur_head_volume=head[1], bur_head_years=head[2], bur_ratio_geo=r_geo, bur_d_geo=d_anchor_geo,
              bur_d_min=min(d_anchor), bur_d_tie=d_tie, bur_margin_geo=margin_at(d_anchor_geo), bur_margin_min=margin_at(min(d_anchor)),
              bur_margin_max=margin_at(max(d_recip)), bur_margin_both=float(d_both @ w), bur_flip_meas=m.flip_mass(d_meas, w),
              bur_p50_norm=rows_p[1][3], bur_p50_mc=rows_p[1][4], bur_p10_norm=rows_p[1][5], bur_p10_mc=rows_p[1][6])
