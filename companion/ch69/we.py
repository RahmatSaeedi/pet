r"""Chapter 69 worked examples 69-1 to 69-6: the programs that CHECK the hand solutions printed in the book.
Each example prints to expected/weK.txt.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch69/we.py"""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

import l_fcr as F6   # imported only for its cost elements; an import writes nothing
import l_opt as O4   # likewise for the staged-investment values

MAIN = __name__ == "__main__"
c.WRITE = MAIN
LINES = c.CBS["lines"]
EPCM, OWN = c.CBS["epcm_fraction"], c.CBS["owner_fraction"]

# ------------------------------------------------------------------ WE 69-1: cost per delivered GBq at three rates
r = Report()
r.line("WE 69-1: cost of a delivered GBq and break-even volume, three rates")
CAP, FIX, VAR, LIFE = c.C5["capex"], c.C5["fixed"], c.C5["var"], c.C5["life"]
Q0 = c.FDG_DOSES_PER_A
# [start: we1]
dose_GBq = c.CAM["dose_MBq_at_injection"] / 1000.0
def per_dose(rate, Q=Q0):
    return m.cost_per_dose(CAP["B"], FIX["B"], VAR["B"], LIFE["B"], rate, Q)
def per_dose_A(rate, Q=Q0):
    return m.cost_per_dose(CAP["A"], FIX["A"], VAR["A"], LIFE["A"], rate, Q)
def breakeven(rate, lo=1000.0, hi=60000.0):
    f = lambda Q: per_dose(rate, Q) - per_dose_A(rate, Q)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)
# [end: we1]
rows = []
for rt in (c.RT["low"], c.RT["mid"], c.RT["high"]):
    rows.append([rt, m.crf(rt, LIFE["B"]), CAP["B"] * 1e6 * m.crf(rt, LIFE["B"]), per_dose(rt), per_dose(rt) / dose_GBq, per_dose_A(rt), breakeven(rt)])
r.table(["rate", "crf(20)", "capital cu/a", "B per dose", "per GBq", "A per dose", "break-even Q"], rows,
        ["", ".5f", ".0f", ".2f", ".1f", ".2f", ".0f"])
r.line()
r.kv("demand (Chapter 1 need via Chapter 5)", Q0, ".0f", "doses/a")
r.kv("break-even over demand at 0.05", rows[0][6] / Q0, ".3f")
r.kv("break-even over demand at 0.08", rows[2][6] / Q0, ".3f")
r.kv("break-even rise from 0.05 to 0.08", rows[2][6] / rows[0][6] - 1, ".4f")
r.kv("B per dose, 0.08 over 0.05", rows[2][3] / rows[0][3] - 1, ".4f")
r.kv("Chapter 5 printed break-even (rate 0.08)", c.read_kv("companion/ch05/expected/we5_lcod.txt", "A/B break-even FDG doses per year "), ".0f", "doses/a")
r.line()
r.line("Chapter 5's three options over their own lives (rates 0.05 and 0.08)")
orows = []
for opt in ("A", "B", "C"):
    for rt in (c.RT["low"], c.RT["high"]):
        cs = [CAP[opt] * 1e6] + [FIX[opt] * 1e6 + VAR[opt] * Q0] * LIFE[opt]
        us = [0.0] + [Q0] * LIFE[opt]
        pvc = sum(x / (1 + rt) ** t for t, x in enumerate(cs))
        orows.append([opt, rt, LIFE[opt], pvc / 1e6, m.levelized(cs, us, rt)])
r.table(["option", "rate", "life a", "PV costs Mcu", "cost/dose"], orows, ["", ".2f", ".0f", ".2f", ".2f"])
r.line("Row C puts the WHOLE reactor on FDG doses; Chapter 5 charges share 0.0")
r.kv("reactor share charged to FDG (Chapter 5)", c.C5["reactor_share"], ".1f")
r.kv("C charged that share: cost per dose = B's, at 0.08", per_dose(0.08), ".2f", "cu")
r.kv("C with the whole reactor on FDG, at 0.08", orows[5][4], ".2f", "cu")
r.kv("   that over B's", orows[5][4] / per_dose(0.08), ".2f")
r.kv("PV of costs: A over B at 0.08", orows[1][3] / orows[3][3], ".4f")
r.kv("cost per dose: A over B at 0.08", orows[1][4] / orows[3][4], ".4f")
if MAIN:
    r.save(c.out("we1"))
    c.publish(we1_B_005=rows[0][3], we1_B_007=rows[1][3], we1_B_008=rows[2][3], we1_be_005=rows[0][6], we1_be_007=rows[1][6], we1_be_008=rows[2][6])

# ------------------------------------------------------------------ WE 69-2: the tornado on availability and demand
r = Report()
r.line("WE 69-2: tornado on availability and demand, cost per dose of option B")
# [start: we2]
F = CAP["B"] * 1e6 * m.crf(0.08, LIFE["B"]) + FIX["B"] * 1e6
A1 = c.H66["chain.fdg_available_one_crew"]["value"]
pb = VAR["A"]
def cpd(demand=1.0, A=A1):
    return F / (Q0 * demand) + A * VAR["B"] + (1.0 - A) * pb
lo_d, hi_d = c.TOR["demand"]
lo_a, hi_a = c.TOR["availability"]
base = cpd()
swing_d = cpd(1 + lo_d) - cpd(1 + hi_d)
swing_a = cpd(A=lo_a) - cpd(A=hi_a)
# [end: we2]
r.kv("annual fixed cost F", F / 1e6, ".4f", "Mcu")
r.kv("Chapter 66 availability, one crew", A1, ".6f")
r.kv("backup price (option A purchase)", pb, ".0f", "cu/dose")
r.kv("base cost per dose", base, ".2f", "cu")
r.line()
r.table(["case", "demand x", "availability", "cost per dose"],
        [["demand low", 1 + lo_d, A1, cpd(1 + lo_d)], ["demand high", 1 + hi_d, A1, cpd(1 + hi_d)],
         ["availability low", 1.0, lo_a, cpd(A=lo_a)], ["availability high", 1.0, hi_a, cpd(A=hi_a)]],
        ["", ".2f", ".4f", ".2f"])
r.kv("swing from demand", swing_d, ".2f", "cu")
r.kv("swing from availability", swing_a, ".2f", "cu")
r.kv("ratio of the two swings", swing_d / swing_a, ".1f")
r.kv("range of demand multiplier", hi_d - lo_d, ".2f")
r.kv("range of availability", hi_a - lo_a, ".2f")
r.kv("swing per unit of input range, demand", swing_d / (hi_d - lo_d), ".1f", "cu")
r.kv("swing per unit of input range, availability", swing_a / (hi_a - lo_a), ".1f", "cu")
if MAIN:
    r.save(c.out("we2"))
    c.publish(we2_swing_d=swing_d, we2_swing_a=swing_a, we2_base=base)

# ------------------------------------------------------------------ WE 69-3: the date to announce
r = Report()
r.line("WE 69-3: the date to announce, closed form against simulation (A-1371, A-1372)")
NET = m.Net(c.M62C.TASKS)
S62 = c.M62C.CH["dur_logsd"]
rng = np.random.default_rng(int(c.SCH["seed"]) + 31)
n3 = 100000
# [start: we3]
D = NET.dur[None, :] * np.exp(S62 * rng.standard_normal((n3, len(NET.names))))
L, _ = NET.lengths(D)
q50, s50 = m.quantile_batches(L, 0.50, 20)
q90, s90 = m.quantile_batches(L, 0.90, 20)
sg = math.log(q90 / q50) / m.Phiinv(0.90)
stand, early = c.DLY["standby_Mcu_per_d"], c.DLY["early_cost_Mcu_per_d"]
frac = stand / (stand + early)
D_star = q50 * math.exp(sg * m.Phiinv(frac))
def e_late(Dd):   # E[(T - D)+] of a lognormal with median q50 and log-sd sg
    d1 = (math.log(q50 / Dd) + 0.5 * sg * sg) / sg
    return q50 * math.exp(0.5 * sg * sg) * m.Phi(d1) - Dd * m.Phi(d1 - sg)
# [end: we3]
q_mc, s_mc = m.quantile_batches(L, frac, 20)
r.kv("histories", n3, "d")
r.kv("P50 of the project length", q50, ".2f", "d")
r.kv("   standard error", s50, ".3f", "d")
r.kv("P90 of the project length", q90, ".2f", "d")
r.kv("   standard error", s90, ".3f", "d")
r.kv("fitted log-sd  ln(P90/P50)/z90", sg, ".5f")
r.kv("critical fractile", frac, ".5f")
r.kv("D* from the lognormal fit", D_star, ".2f", "d")
r.kv("D* straight from the sample quantile", q_mc, ".2f", "d")
r.kv("   standard error of that quantile", s_mc, ".3f", "d")
r.kv("   difference fit minus sample", D_star - q_mc, ".3f", "d")
r.kv("E[(T-422)+] lognormal fit", e_late(422.0), ".3f", "d")
r.kv("E[(T-422)+] sample", float(np.maximum(L - 422.0, 0).mean()), ".3f", "d")
r.kv("   standard error", float(np.maximum(L - 422.0, 0).std(ddof=1) / math.sqrt(n3)), ".3f", "d")
cost = lambda Dd, Lx: stand * float(np.maximum(Lx - Dd, 0).mean()) + early * float(np.maximum(Dd - Lx, 0).mean())
r.kv("cost of announcing the planned 422 d (sample)", cost(422.0, L), ".4f", "Mcu")
r.kv("cost of announcing D* (sample)", cost(q_mc, L), ".4f", "Mcu")
r.kv("saving by announcing D*", cost(422.0, L) - cost(q_mc, L), ".4f", "Mcu")
if MAIN:
    r.save(c.out("we3"))
    c.publish(we3_Dstar_fit=D_star, we3_Dstar_mc=q_mc, we3_sigma=sg, we3_e_late=e_late(422.0))

# ------------------------------------------------------------------ WE 69-4: a class-3 estimate becomes a budget
r = Report()
r.line("WE 69-4: from a base estimate and a class to a budget at 80 % (A-1360, A-1361)")
# [start: we4]
base = sum(v for _, v in LINES) * (1 + EPCM) * (1 + OWN)
i3 = c.CLS["class_no"].index(3)
lo, hi = c.CLS["low"][i3], c.CLS["high"][i3]
sigma, med = m.lognormal_from_band(lo, hi, c.CLS["confidence"])
z80 = m.Phiinv(0.80)
p80 = base * med * math.exp(sigma * z80)
p_over = m.p_exceed_estimate(med, sigma)
p_flat = m.Phi(math.log(1.10 / med) / sigma)
# [end: we4]
r.kv("direct cost (Chapter 5 capex of option B)", sum(v for _, v in LINES), ".3f", "Mcu")
r.kv("base estimate", base, ".4f", "Mcu")
r.kv("class 3 band", f"{lo:+.2f} / {hi:+.2f}")
r.kv("sigma", sigma, ".5f")
r.kv("median over estimate", med, ".5f")
r.kv("z at 0.80", z80, ".4f")
r.kv("P80 over estimate", med * math.exp(sigma * z80), ".5f")
r.kv("P80 budget", p80, ".4f", "Mcu")
r.kv("contingency at P80", p80 - base, ".4f", "Mcu")
r.kv("   as % of the base estimate", 100 * (p80 - base) / base, ".2f")
r.kv("P(actual > estimate)", p_over, ".5f")
r.kv("expected overrun over the estimate", m.expected_overrun_ratio(med, sigma) * base, ".4f", "Mcu")
r.kv("probability that estimate + 10 % suffices", p_flat, ".5f")
rng = np.random.default_rng(int(c.UNC["seed"]) + 9)
X = base * med * np.exp(sigma * rng.standard_normal(200000))
q, s = m.quantile_batches(X, 0.80, 20)
r.kv("sampled P80 (200000 histories, 20 batches)", q, ".4f", "Mcu")
r.kv("   standard error of that quantile", s, ".4f", "Mcu")
r.kv("   difference in standard errors", (q - p80) / s, ".2f")
r.kv("sampled P(actual > estimate)", float((X > base).mean()), ".5f")
r.kv("   standard error", math.sqrt(0.25 / 200000), ".5f")
if MAIN:
    r.save(c.out("we4"))
    c.publish(we4_base=base, we4_p80=p80, we4_contingency=p80 - base, we4_p_over=p_over, we4_p_flat=p_flat)

# ------------------------------------------------------------------ WE 69-5: the staged investment
r = Report()
r.line("WE 69-5: build large, build small, or stage it (A-1373)")
# [start: we5]
a20 = m.annuity(c.RT["high"], c.STG["life_a"])
Q_base = c.STG["scenarios"]["base"][1]
v_dose = c.STG["value_per_dose_cu"] / 1e6
LG, SM = c.STG["large"], c.STG["small"]
def base_pv(P):
    margin = v_dose * min(Q_base, P["K"]) - P["fixed_Mcu"]
    return -P["capex_Mcu"] + margin * a20
large_base, small_base = base_pv(LG), base_pv(SM)
# [end: we5]
r.kv("annuity factor a(0.08, 20)", a20, ".4f")
r.kv("large, base scenario: annual margin", v_dose * min(Q_base, c.STG["large"]["K"]) - c.STG["large"]["fixed_Mcu"], ".3f", "Mcu/a")
r.kv("large, base scenario: PV", large_base, ".3f", "Mcu")
r.kv("small, base scenario: annual margin", v_dose * min(Q_base, c.STG["small"]["K"]) - c.STG["small"]["fixed_Mcu"], ".3f", "Mcu/a")
r.kv("small, base scenario: PV", small_base, ".3f", "Mcu")
r.line()
rows = [[nm, p, O4.V[nm]["large"], O4.V[nm]["small"], O4.V[nm]["staged"]] for nm, (p, _) in c.STG["scenarios"].items()]
r.table(["scenario", "p", "large", "small", "staged"], rows, ["", ".2f", ".3f", ".3f", ".3f"])
r.line()
for k in ("large", "small", "staged"):
    r.kv(f"expected value, {k}", O4.ev[k], ".4f", "Mcu")
r.kv("expected value with perfect information", O4.evpi_val, ".4f", "Mcu")
r.kv("value of perfect information", O4.evpi_val - O4.best_now, ".4f", "Mcu")
r.kv("value of flexibility", O4.ev["staged"] - max(O4.ev["large"], O4.ev["small"]), ".4f", "Mcu")
r.kv("check: base-scenario PV of large equals the tree's", large_base - O4.V["base"]["large"], ".2e", "Mcu")
if MAIN:
    r.save(c.out("we5"))
    c.publish(we5_ev_staged=O4.ev["staged"], we5_ev_large=O4.ev["large"], we5_evpi=O4.evpi_val - O4.best_now)

# ------------------------------------------------------------------ WE 69-6: a two-step lattice by hand
r = Report()
r.line("WE 69-6: the option to wait on a two-step lattice, and the limit (A-1374)")
La = c.LAT
rf = c.RT["risk_free"]
delta = 1.0 / m.annuity(c.RT["high"], c.STG["life_a"])
# [start: we6]
dt = La["T_a"] / 2.0
u = math.exp(La["sigma"] * math.sqrt(dt))
d = 1.0 / u
p = (math.exp((rf - delta) * dt) - d) / (u - d)
disc = math.exp(-rf * dt)
V0 = La["V0_Mcu"]
V = [[V0], [V0 * d, V0 * u], [V0 * d * d, V0, V0 * u * u]]
K = La["strike_Mcu"]
end = [max(v - K, 0.0) for v in V[2]]
cont_dn = disc * (p * end[1] + (1 - p) * end[0])
cont_up = disc * (p * end[2] + (1 - p) * end[1])
eu_root = disc * (p * cont_up + (1 - p) * cont_dn)
am_dn, am_up = max(cont_dn, V[1][0] - K), max(cont_up, V[1][1] - K)
am_root = max(disc * (p * am_up + (1 - p) * am_dn), V[0][0] - K)
# [end: we6]
r.kv("delta = 1 / a(0.08, 20)", delta, ".5f")
r.kv("u = exp(sigma sqrt(dt))", u, ".5f")
r.kv("d = 1 / u", d, ".5f")
r.kv("risk-neutral up probability p", p, ".5f")
r.kv("discount per step", disc, ".5f")
r.line()
r.table(["node", "V", "payoff"], [["uu", V[2][2], end[2]], ["ud", V[2][1], end[1]], ["dd", V[2][0], end[0]]], ["", ".4f", ".4f"])
r.kv("continuation at the up node (year 1.5)", cont_up, ".4f", "Mcu")
r.kv("   exercise value there", V[1][1] - K, ".4f", "Mcu")
r.kv("continuation at the down node", cont_dn, ".4f", "Mcu")
r.kv("   exercise value there", V[1][0] - K, ".4f", "Mcu")
r.kv("European value (two steps)", eu_root, ".5f", "Mcu")
r.kv("American value (two steps)", am_root, ".5f", "Mcu")
r.kv("model.crr European, 2 steps", m.crr(La["V0_Mcu"], K, La["T_a"], La["sigma"], rf, delta, 2, False)[0], ".5f", "Mcu")
r.kv("model.crr American, 2 steps", m.crr(La["V0_Mcu"], K, La["T_a"], La["sigma"], rf, delta, 2, True)[0], ".5f", "Mcu")
r.kv("Black-Scholes (closed form)", m.bs_call(La["V0_Mcu"], K, La["T_a"], La["sigma"], rf, delta), ".5f", "Mcu")
r.kv("static NPV V0 - K", La["V0_Mcu"] - K, ".3f", "Mcu")
if MAIN:
    r.save(c.out("we6"))
    c.publish(we6_eu2=eu_root, we6_am2=am_root, we6_p=p)

# ------------------------------------------------------------------ WE 69-7: who pays for the reactor
r = Report()
r.line("WE 69-7: the therapy mission's share of the reactor under four keys (A-1368)")
# [start: we7]
A_, B_, C_, D_, E_ = F6.elements(0.08)
full = A_ + B_ + C_ + D_ + E_
shared = A_ + B_ + C_ + D_
KEYS = (("space-time", c.FCR["key_space_time"]),
        ("revenue", c.FCR["key_revenue"]),
        ("hours", c.FCR["key_hours"]), ("equal", [0.25] * 4))
th = {k: shared * v[0] / sum(v) + E_ for k, v in KEYS}
# [end: we7]
r.kv("A capital (annuity of 260 over 40 a at 0.08)", A_, ".4f", "Mcu/a")
r.kv("B + C + E", B_ + C_ + E_, ".3f", "Mcu/a")
r.kv("D decommissioning (sinking fund)", D_, ".4f", "Mcu/a")
r.kv("full cost A + B + C + D + E", full, ".4f", "Mcu/a")
r.line()
r.table(["key", "therapy Mcu/a", "cu per dose"], [[k, v, v * 1e6 / c.FCR["therapy_doses_per_a"]] for k, v in th.items()], ["", ".3f", ".0f"])
r.kv("highest over lowest", max(th.values()) / min(th.values()), ".4f")
r.kv("sum of the four missions under space-time (check)", sum(shared * k / sum(c.FCR["key_space_time"]) for k in c.FCR["key_space_time"]) + E_, ".4f", "Mcu/a")
if MAIN:
    r.save(c.out("we7"))
    c.publish(we7_full=full, we7_th_spacetime=th["space-time"], we7_th_revenue=th["revenue"], we7_ratio=max(th.values()) / min(th.values()))
