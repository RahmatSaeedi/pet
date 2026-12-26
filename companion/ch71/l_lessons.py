r"""Chapter 71: the hand calculations of the lessons and examples that the older programs do not print.
Every input is read by name (Chapter 5 scores, costs, availabilities; Chapters 59, 66, 68 keys).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch71/l_lessons.py"""
import math
import os

import numpy as np

import common as c
import l_puzzle as pz
import l_status as ls
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
S, w0 = pz.S, pz.w0
T = S @ w0
r = Report()

# ---------------------------------------------------------------- one weight raised, the others scaled in proportion
# [start: one_weight]
def cross(i, k, j):
    """Weight of row j at which options i and k tie when the other weights keep their proportions."""
    rest = w0.copy(); rest[j] = 0; rest /= rest.sum()
    a, b = (S[i] - S[k]) @ rest, S[i, j] - S[k, j]
    x = a / (a - b) if abs(a - b) > 1e-12 else np.nan
    return x if 0 <= x <= 1 else np.nan
# [end: one_weight]

r.line("base totals: buy, cyclotron, cyclotron and reactor")
r.kv("totals", " ".join(f"{t:.4f}" for t in T))
r.line("first place lost when ONE weight grows, the others in proportion")
rows = []
for j in range(7):
    x1, x2 = cross(0, 1, j), cross(0, 2, j)
    rows.append([c.CRIT[j], w0[j], x1, x2])
r.table(["row", "weight", "cyclotron passes at", "reactor option at"], rows, ["", ".2f", ".3f", ".3f"])
J = [2, 3, 4, 5, 6]
WJ = float(w0[J].sum())
r.kv("weight of the five judged rows", WJ, ".2f")
r.kv("lead over the cyclotron", T[0] - T[1], ".4f")
r.kv("lead over the reactor option", T[0] - T[2], ".4f")
r.kv("points on all judged rows, cyclotron up only", (T[0] - T[1]) / WJ, ".3f")
r.kv("the same, cyclotron up and buy down", (T[0] - T[1]) / WJ / 2, ".3f")
r.kv("points on all judged rows, reactor option up only", (T[0] - T[2]) / WJ, ".3f")
r.kv("the same, reactor option up and buy down", (T[0] - T[2]) / WJ / 2, ".3f")
r.kv("points on breadth alone, cyclotron", (T[0] - T[1]) / w0[2], ".3f")
r.line()

# ---------------------------------------------------------------- the reactor's bill put into the cost row
cost = c.W5.solve()[1]
A_, B_ = cost["A"], cost["B"]
unit = c.W5.solve()[2] / c.W5.solve()[0]
rng = np.random.default_rng(71002)
U = rng.dirichlet(np.ones(7), 400000)
r.line("share s of the reactor's yearly bill charged to FDG")
rows, sh = [], {}
for s in (0, .01, .05, .10, .25, 1.0):
    M_ = S.copy()
    M_[2, 1] = 10 * A_ / (B_ + s * unit)
    t = M_ @ w0
    p = pz.first_share(U @ M_.T)
    sh[s] = (B_ + s * unit, M_[2, 1], t[2], *p)
    rows.append([s, B_ + s * unit, M_[2, 1], t[2], *p])
r.table(["s", "per dose", "cost score", "total", "buy", "cyc", "reactor"], rows, [".2f", ".1f", ".3f", ".3f", ".4f", ".4f", ".4f"])
r.kv("slope, units per dose per unit share", unit, ".1f")
r.kv("share for one per cent more than the cyclotron", 0.01 * B_ / unit, ".5f")
r.line()

# ---------------------------------------------------------------- burden of 59 and 68 in the score table
r.line("burden row from Chapters 59 and 68")
rows = []
for lab, x in (("volume", ls.r_BC[1]), ("mass", ls.r_BC[0]), ("years", ls.r_BC[2]), ("geometric mean", ls.r_geo)):
    for rule, sb, sc in (("cyc = 6", 6.0, 6.0 * x), ("best = 10", 10.0, 10.0 * x)):
        M_ = S.copy(); M_[1, 3], M_[2, 3] = sb, sc
        t = M_ @ w0
        rows.append([lab, x, rule, sc, *t])
r.table(["measure", "ratio", "rule", "score", "buy", "cyc", "reactor"], rows, ["", ".4f", "", ".2f", ".3f", ".3f", ".3f"])
M_ = S.copy(); M_[2, 3] = 6 * ls.r_geo
p = pz.first_share(U @ M_.T)
r.kv("all weightings, reactor option scored 6 x mean ratio", " ".join(f"{x:.4f}" for x in p))
r.line()

# ---------------------------------------------------------------- supply
r.line("supply: days without FDG and lost appointments (250 days, 17.24 a day)")
per_day = float(c.C5.fdg_need_per_year()) / c.WORK_DAYS
r.kv("appointments a day", per_day, ".3f")
u_s, u_c, b = 1 - c.AVAIL["regional_supplier"], 1 - c.AVAIL["onsite_cyclotron"], c.BETA
c66 = c.data.reg("ops66.chain")
A_SYN = c66["synthesis"]["mtbf_d"] / (c66["synthesis"]["mtbf_d"] + c66["synthesis"]["mttr_d"])
b2 = 0.02                                       # Chapter 5's value for unlike sources (d2-shared)
def ccf(u1, u2, be, lo):
    """independent part and common part of the unavailability of two sources (common share be of the smaller one)."""
    return (1 - be) ** 2 * u1 * u2, be * lo
cases = [("one supplier", u_s, 0.0), ("two like suppliers, independent", u_s ** 2, 0.0),
         ("two like suppliers, beta 0.10", *ccf(u_s, u_s, b, u_s)), ("two unlike suppliers, beta 0.02", *ccf(u_s, u_s, b2, u_s)),
         ("cyclotron and supplier, independent", u_c * u_s, 0.0), ("cyclotron and supplier, beta 0.02", *ccf(u_c, u_s, b2, u_c))]
u66 = 1 - c.ho(66, "chain.fdg_available_one_crew")
cases += [("Ch 66 line and supplier, independent", u66 * u_s, 0.0), ("same, beta 0.02", *ccf(u66, u_s, b2, u66))]
rows = []
for lab, a, q in cases:
    rows.append([lab, 250 * a, 250 * q, 250 * (a + q), 250 * (a + q) * per_day])
r.table(["sources", "own d", "common d", "days", "lost"], rows, ["", ".3f", ".3f", ".3f", ".2f"])
u_pair = (1 - b) ** 2 * u_s ** 2 + b * u_s
r.kv("cyclotron unavailability at the tie with two like suppliers", u_pair / u_s, ".4f")
# [start: tie]
def tie(target, us, be):
    """Unavailability u of the own line at which it and a supplier (us) reach `target`.  The common part is be times the SMALLER of the
    two unavailabilities: u itself below us, us above it."""
    q = (1 - be) ** 2
    u = target / (q * us + be)
    return u if u <= us else (target - be * us) / (q * us)
# [end: tie]
u_un = (1 - b2) ** 2 * u_s ** 2 + b2 * u_s
r.kv("the same with beta 0.02", tie(u_pair, u_s, b2), ".4f")
r.kv("the same against two unlike suppliers, beta 0.02", tie(u_un, u_s, b2), ".4f")
u_syn = 1 - c.ho(66, "chain.fdg_available_one_crew") * A_SYN
r.kv("synthesis module added (Chapter 66), line", u_syn, ".4f")
r.kv("  with a supplier, lost", 250 * sum(ccf(u_syn, u_s, b2, min(u_syn, u_s))) * per_day, ".2f")
uw = 1 - c.SUPPLIER_WEEK
pw = (1 - b) ** 2 * uw ** 2 + b * uw
r.kv("Lu-177: reactor needs weeks, no common cause", 1 - pw / uw, ".4f")
r.kv("Lu-177: reactor needs weeks, beta 0.02", 1 - tie(pw, uw, b2), ".4f")
pl = 1 - c.ho(66, "schedule.planned_outage_days_per_year") / 364
r.kv("Lu-177: Chapter 66 line with planned stops", c.ho(66, "chain.reactor_product_available_one_crew") * pl, ".4f")
s_no = 10 * (1 - u_c / u_s)
t_no = [T[i] + w0[0] * (s_no - S[i, 0]) for i in (1, 2)]
r.line(f"no supplier left: score {s_no:.1f}, lost {250 * u_c * per_day:.0f}, totals {t_no[0]:.2f} {t_no[1]:.2f}")
r.line()

# ---------------------------------------------------------------- money per dose
r.line("money per dose, rate 0.08")
F = {}
for k in ("A", "B"):
    F[k] = c.COSTS["capex_M"][k] * 1e6 * m.crf(c.RATES["ch5"], c.COSTS["lifetime_a"][k]) + c.COSTS["fixed_opex_M"][k] * 1e6
    r.kv(f"fixed a year, {k}", F[k], ".0f")
    r.kv(f"annuity factor, {k}", m.crf(c.RATES["ch5"], c.COSTS["lifetime_a"][k]), ".4f")
    r.kv(f"variable per dose, {k}", c.COSTS["variable_per_dose"][k], ".0f")
r.kv("turning volume", (F["B"] - F["A"]) / 275, ".1f")
for vol in (4309.5, 7809.5, 10413.5):
    r.kv(f"per dose at {vol}", f"{F['A']/vol+320:.1f} {F['B']/vol+45:.1f}")
# cost scores and totals at the network volume
vol = c.VOLUMES["network_y10"]
ca, cb = F["A"] / vol + 320, F["B"] / vol + 45
best = min(ca, cb)
M_ = S.copy(); M_[:, 1] = [10 * best / ca, 10 * best / cb, 10 * best / cb]
r.kv("totals with the cost row at the network volume", " ".join(f"{t:.3f}" for t in M_ @ w0))
r.kv("all weightings, first place", " ".join(f"{x:.4f}" for x in pz.first_share(U @ M_.T)))
r.kv("largest lead of the cyclotron there", pz.best_lead(M_, 1)[0], ".3f")
r.line()

# ---------------------------------------------------------------- the worked examples
r.line("example 1: three storage rooms, rows walk / price / space")
E1 = np.array([[9, 3, 6], [3, 9, 6], [5, 6, 6]], float)
E2 = E1.copy(); E2[2, 0] = 6.5
r.kv("largest lead of the third room, walk 5", pz.best_lead(E1, 2)[0], ".3f")
r.kv("largest lead of the third room, walk 6.5", pz.best_lead(E2, 2)[0], ".3f")
r.kv("mixture t = 0.4", " ".join(f"{x:.1f}" for x in .4 * E1[0] + .6 * E1[1]))
r.line("example 2: other weights")
w2 = np.array([.15, .15, .25, .10, .10, .10, .15])
t2 = S @ w2
r.kv("totals", " ".join(f"{x:.4f}" for x in t2))
r.kv("weight to the tie, buying and reactor option", (t2[0] - t2[2]) / 14, ".4f")
r.line("example 3: two ways to a hospital, 300 days, 10 a day")
a3 = .81 * .04 ** 2 + .10 * .04
b3 = .98 ** 2 * .06 * .04 + .02 * .04
r.kv("way 1, way 2, days", f"{300 * a3:.3f} {300 * b3:.3f}")
r.kv("limit of the own machine", (a3 - .02 * .04) / (.98 ** 2 * .04), ".4f")
r.line("example 4: rate 0.05")
f1, f2 = 2 * m.crf(.05, 15) + .6, 14 * m.crf(.05, 20) + 2.2
r.kv("turning volume", (f2 - f1) * 1e6 / 275, ".1f")
r.kv("per dose at 8000", f"{f1 * 1e6 / 8000 + 320:.1f} {f2 * 1e6 / 8000 + 45:.1f}")

r.line()

# ---------------------------------------------------------------- mixtures: one is no proof, t is solved row by row
r.line("mixtures of two plans: is there ONE t good for every row?")
# [start: t_range]
def t_range(a, b, x):
    """The t between 0 and 1 for which t a + (1 - t) b is at least x in EVERY row; None when the rows contradict each other."""
    lo, hi = 0.0, 1.0
    for aj, bj, xj in zip(a, b, x):
        if aj > bj:
            lo = max(lo, (xj - bj) / (aj - bj))
        elif aj < bj:
            hi = min(hi, (bj - xj) / (bj - aj))
        elif bj < xj:
            return None
    return (lo, hi) if lo <= hi + 1e-12 else None
# [end: t_range]
C1 = np.array([[8, 2, 6], [2, 9, 4], [5.2, 5, 4]], float)
C2 = np.array([[8, 2, 6], [2, 9, 4], [5.2, 5, 5.5]], float)
for lab, M_ in (("cyclotron", S[[0, 2, 1]]), ("(5.2, 5, 4)", C1), ("(5.2, 5, 5.5)", C2), ("(5, 6, 4)", np.array([[8, 2, 5], [2, 8, 5], [5, 6, 4]], float))):
    q = t_range(*M_)
    lead = pz.best_lead(M_, 2)
    r.kv(lab, ("none" if q is None else f"{q[0]:.4f} to {q[1]:.4f}") + f"; lead {lead[0]:.3f}")
    r.line("  at weights " + " ".join(f"{v:.2f}" for v in lead[1]))
r.kv("half mixture of the first case", " ".join(f"{v:.2f}" for v in (C1[0] + C1[1]) / 2))
r.kv("t = 0.55", " ".join(f"{v:.2f}" for v in .55 * C1[0] + .45 * C1[1]))
r.kv("w reliability from 1.105 w = 7 (1 - w)", 7 / (7 + S[2, 0] - S[0, 0]), ".3f")
wt = np.array([.86, 0, 0, .14, 0, 0, 0])
r.kv("totals there", " ".join(f"{v:.2f}" for v in S @ wt))
W1 = U[(U @ S.T).argmax(axis=1) == 1]
r.kv("cyclotron first: mean weights", " ".join(f"{v:.2f}" for v in W1.mean(axis=0)))
r.kv("  smallest reliability plus burden", float((W1[:, 0] + W1[:, 3:6].sum(axis=1)).min()), ".2f")
r.line()

# ---------------------------------------------------------------- the ways to lose the first place
r.line("the ways to lose the first place")
def vol_totals(v):
    a_, b_ = F["A"] / v + 320, F["B"] / v + 45
    M_ = S.copy(); lo_ = min(a_, b_); M_[:, 1] = [10 * lo_ / a_, 10 * lo_ / b_, 10 * lo_ / b_]
    return M_ @ w0
lo, hi = 8000.0, 20000.0
for _ in range(60):
    mid = (lo + hi) / 2
    t = vol_totals(mid)
    lo, hi = (mid, hi) if t[0] > t[1] else (lo, mid)
v_eq = lo
r.kv("doses a year where the cyclotron passes buying", v_eq, ".0f")
S5 = np.column_stack([S[:, 0], S[:, 1], S[:, 2], S[:, 3:6].mean(axis=1), S[:, 6]])
for wb in (.12, .32):
    w5 = np.array([w0[0], w0[1], w0[2], wb, w0[6]])
    r.kv(f"one burden row of weight {wb}", " ".join(f"{v:.2f}" for v in S5 @ (w5 / w5.sum())))
r.kv("least weight moved: reactor option, cyclotron", f"{m.flip_mass(S[0] - S[2], w0):.3f} {m.flip_mass(S[0] - S[1], w0):.3f}")
def gap(x, i, down):
    M_ = S.copy(); M_[i, J] = np.minimum(10, M_[i, J] + x)
    if down: M_[0, J] = np.maximum(0, M_[0, J] - x)
    return (M_[0] - M_[i]) @ w0
def root(fn, lo, hi):
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if fn(mid) > 0 else (lo, mid)
    return lo
for i, n in ((1, "cyclotron"), (2, "reactor option")):
    r.kv(f"cap at ten, {n}: up; up and buying down", f"{root(lambda x: gap(x, i, False), 0, 8):.2f} {root(lambda x: gap(x, i, True), 0, 8):.2f}")
def corner(h):
    """Every weight moved by the full h, each in the direction that hurts buying against the reactor option."""
    d_ = S[0] - S[2]
    return (w0 * np.where(d_ > 0, 1 - h, 1 + h)) @ d_
r.kv("all weights against buying, reactor option at", root(corner, 0, .9), ".3f")
r.kv("the largest gain at +-1, reactor option", 2 * WJ, ".2f")
s1 = S.copy(); s1[2, 1] = sh[1.0][1]
rest = w0.copy(); rest[2] = 0; rest /= rest.sum()
aa, bb = (s1[0] - s1[2]) @ rest, s1[0, 2] - s1[2, 2]
r.kv("breadth weight for the reactor option when doses pay all", aa / (aa - bb), ".3f")
s10 = S.copy(); s10[1, 1] = 10
r.kv("cyclotron with cost score 10, share of all weightings", float(pz.first_share(U @ s10.T)[1]), ".3f")
r.line()

# ---------------------------------------------------------------- burden: how wrong would the count have to be?
r.line("burden: factors")
r3 = [ls.r_BC[1], ls.r_BC[0], ls.r_BC[2]]
def geo_at(k):
    v_, m_ = k * ls.V_cyc, k * ls.M_cyc
    return float(np.prod([v_ / (v_ + ls.V_rea), m_ / (m_ + ls.M_rea), min(1, k * ls.T_cyc / max(k * ls.T_cyc, ls.T_rea))]) ** (1 / 3))
r.kv("all three larger by a factor until x = 2/3", root(lambda k: 2 / 3 - geo_at(k), 1, 100), ".1f")
r.kv("volume alone, mass alone, years alone", f"{2 * ls.V_rea / ls.V_cyc:.1f} {2 * ls.M_rea / ls.M_cyc:.1f} {2 / 3 * ls.T_rea / ls.T_cyc:.1f}")
dlog = 2 * math.log10(1 / ls.r_geo)
r.kv("two points for every factor of ten: d, lead", f"{dlog:.2f} {.24 + .12 * (dlog - 4):.3f}")
with open(os.path.join(c.ROOT, "companion", "ch59", "expected", "l_profile.txt"), encoding="utf-8") as fh:
    txt = fh.read().split("depth 31.803")[1]          # Chapter 59's highest flux; the split fails if that chapter changes
Mh, Th = float(txt.split(" t ")[1].split(",")[0]), float(txt.split("wait ")[1].split(",")[0])
Vh = Mh / ls.rho_c
xh = float(np.prod([Vh / (Vh + ls.V_rea), Mh / (Mh + ls.M_rea), Th / ls.T_rea]) ** (1 / 3))
r.kv("highest flux of Chapter 59: t, a, x, lead by rule 1", f"{Mh:.1f} {Th:.1f} {xh:.3f} {.24 + .12 * (6 * (1 - xh) - 4):.3f}")
r.line()
r.line("the closed form of the section on 0.81 per cent")
a_, b_ = S[1, 0] - S[0, 0], S[0, 1] - S[1, 1]
A_c, B_c, C_c = 1 + 3 / a_, 2 + 1 / a_, 2.0
g = (1 / A_c ** 2 + 1 / B_c ** 2 + 1 / C_c ** 2 + 1 / (A_c * B_c) + 1 / (A_c * C_c) + 1 / (B_c * C_c)) / (A_c * B_c * C_c)
r.kv("A, B, C, value, first factor, product", f"{A_c:.3f} {B_c:.3f} {C_c:.0f} {g:.4f} {1 / (1 + b_ / a_):.3f} {g / (1 + b_ / a_):.5f}")

if MAIN:
    r.save(c.out("l_lessons"))
    c.publish(les_s1=sh[.01][2], les_thr=u_pair / u_s, les_vol=v_eq, les_dlost_ccf=250 * per_day * (u_pair - sum(ccf(u_c, u_s, b2, u_c))),
              les_move_rea=m.flip_mass(S[0] - S[2], w0), les_joined_rea=float(S5[2] @ (np.array([.22, .20, .18, .12, .08]) / .8)))
