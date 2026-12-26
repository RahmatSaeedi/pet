r"""Lessons d-rates, d-lcoe, d-gbq, d-util and d-tornado: discount rates, levelized cost, delivered GBq, utilisation
and sensitivity (A-1365 ... A-1367).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch69/l_money.py"""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
R3 = [c.RT["low"], c.RT["mid"], c.RT["high"]]             # 0.05, 0.07, 0.08: the book's own three
CAP, FIX, VAR, LIFE = c.C5["capex"], c.C5["fixed"], c.C5["var"], c.C5["life"]
Q0 = c.FDG_DOSES_PER_A

# ------------------------------------------------------------------ d-rates
r = Report()
r.line("The book's three discount rates, side by side (A-1365)")
r.table(["rate", "owner", "pv10", "pv20", "pv40", "a(20)", "a(40)", "crf40"],
        [[rt, own, m.pv(1, rt, 10), m.pv(1, rt, 20), m.pv(1, rt, 40), m.annuity(rt, 20), m.annuity(rt, 40), m.crf(rt, 40)]
         for rt, own in zip(R3, ("ch24,35,68", "ch43", "ch5"))],
        ["", "", ".4f", ".4f", ".4f", ".4f", ".4f", ".5f"])
r.line()
r.kv("pv(1, 40 a) ratio 0.05 over 0.08", m.pv(1, 0.05, 40) / m.pv(1, 0.08, 40), ".4f")
r.kv("a(40) ratio 0.05 over 0.08", m.annuity(0.05, 40) / m.annuity(0.08, 40), ".4f")
r.kv("a(20) ratio 0.05 over 0.08", m.annuity(0.05, 20) / m.annuity(0.08, 20), ".4f")
r.kv("crf(20) ratio 0.08 over 0.05", m.crf(0.08, 20) / m.crf(0.05, 20), ".4f")
r.kv("crf(40) ratio 0.08 over 0.05", m.crf(0.08, 40) / m.crf(0.05, 40), ".4f")
r.line()
r.line("What the rate choice COSTS, in closed form: the LOG sensitivity d ln X / dr")
r.line("A single far flow and a 40 a annuity answer the same 0.03 step differently")
# [start: elast]
rmid, Tq = 0.5 * (0.05 + 0.08), 40


def dln_pv(rr, T):
    """d ln (1+r)^-T / dr = -T/(1+r): EXACT, and independent of T's size."""
    return -T / (1.0 + rr)


def dln_annuity(rr, T):
    """d ln a(r,T) / dr for a(r,T) = (1-(1+r)^-T)/r, differentiated by hand."""
    v = (1.0 + rr) ** (-T)
    return -1.0 / rr + T * v / (1.0 + rr) / (1.0 - v)
# [end: elast]


r.kv("d ln pv40 / dr at the midpoint r = 0.065", dln_pv(rmid, Tq), ".4f", "1/unit r")
r.kv("d ln a(40) / dr at the same midpoint", dln_annuity(rmid, Tq), ".4f", "1/unit r")
r.kv("ratio of the two sensitivities", dln_pv(rmid, Tq) / dln_annuity(rmid, Tq), ".4f")
r.kv("predicted pv40 ratio, exp(-dln x 0.03)", math.exp(-dln_pv(rmid, Tq) * 0.03), ".4f")
r.kv("   measured pv40 ratio", m.pv(1, 0.05, 40) / m.pv(1, 0.08, 40), ".4f")
r.kv("predicted a(40) ratio, exp(-dln x 0.03)", math.exp(-dln_annuity(rmid, Tq) * 0.03), ".4f")
r.kv("   measured a(40) ratio", m.annuity(0.05, 40) / m.annuity(0.08, 40), ".4f")
r.kv("the same ratio read off the two measured ratios, ln/ln",
     math.log(m.pv(1, 0.05, 40) / m.pv(1, 0.08, 40)) / math.log(m.annuity(0.05, 40) / m.annuity(0.08, 40)), ".4f")
r.line("so the rate choice moves a single 40 a flow about 3.1 x more, in log terms,")
r.line("than it moves a 40 a annuity of the same present value.")
rows = []
for Tq_ in (5, 10, 20, 40, 60):
    rows.append([Tq_, dln_pv(rmid, Tq_), dln_annuity(rmid, Tq_),
                 dln_pv(rmid, Tq_) / dln_annuity(rmid, Tq_),
                 m.pv(1, 0.05, Tq_) / m.pv(1, 0.08, Tq_),
                 m.annuity(0.05, Tq_) / m.annuity(0.08, Tq_)])
r.table(["T a", "d ln pv/dr", "d ln a/dr", "ratio", "pv .05/.08", "a .05/.08"],
        rows, ["", ".3f", ".3f", ".3f", ".4f", ".4f"])
r.line("The ratio column starts near 2 at short T and climbs: a long annuity")
r.line("averages early years that barely discount, so the rate bites it less.")
r.line()
r.line("Agreement with Chapter 68's published keys (same rate 0.05, same T = 40)")
r.kv("this chapter pv(1, 40 a) at 0.05", m.pv(1, 0.05, 40), ".10f")
# Chapter 68 publishes no pv factor of its own: this chapter OWNS the discounting machinery and publishes the
# factor at all three rates, so Chapter 68 carries its factor in the BASIS of its payment key instead.  The pv
# factor is recovered from that key by inverting the sinking-fund algebra, which is exact:
#   P/L = r / ((1+r)^T - 1)  =>  1 + r/(P/L) = (1+r)^T  =>  pv = 1 / (1 + r/(P/L)).
r.kv("same, from Chapter 68's payment key inverted",
     1.0 / (1.0 + 0.05 / c.H68["fund.payment_over_liability_per_a.base_rate"]["value"]), ".10f")
r.kv("this chapter sinking P/L at 0.05", m.sinking_over_liability(0.05, 40), ".10f")
r.kv("Chapter 68 fund.payment_over_liability", c.H68["fund.payment_over_liability_per_a.base_rate"]["value"], ".10f")
r.line()
r.line("Nominal against real: (1+r)/(1+e) - 1 (Chapter 68 inflation rows)")
# [start: real]
rows = []
for e in (0.01, 0.02, 0.03):
    re_ = m.real_rate(0.05, e)
    rows.append([e, re_, m.sinking_over_liability(re_, 40)])
# [end: real]
r.table(["inflation e", "real rate", "P/L at real rate"], rows, [".2f", ".5f", ".5f"])
r.line()
r.line("A cost rising with inflation e = 0.02, 1 cu now, paid in year 30, at r = 0.05")
nominal = (1.02 ** 30) / 1.05 ** 30
real = 1.0 / (1.0 + m.real_rate(0.05, 0.02)) ** 30
r.kv("PV with nominal flow and nominal rate", nominal, ".8f")
r.kv("PV with constant-money flow and real rate", real, ".8f")
r.kv("PV ignoring inflation", 1.0 / 1.05 ** 30, ".8f")
r.kv("understatement if inflation is ignored", nominal / (1.0 / 1.05 ** 30), ".4f", "x")
r.line()
r.line("Mid-year convention: a flow spread over the year gets half a year less")
for rt in R3:
    r.kv(f"  factor (1+r)^0.5 at r = {rt}", (1 + rt) ** 0.5, ".5f")
r.line()
r.line("The rate at which buying (A) and the cyclotron (B) cost the same per dose")


def gap(rt, Q):
    return m.cost_per_dose(CAP["B"], FIX["B"], VAR["B"], LIFE["B"], rt, Q) - m.cost_per_dose(CAP["A"], FIX["A"], VAR["A"], LIFE["A"], rt, Q)


def tie_rate(Q, lo=0.0, hi=0.5):
    if gap(lo, Q) * gap(hi, Q) > 0:
        return float("nan")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if gap(lo, Q) * gap(mid, Q) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


rows = [[Q, gap(0.05, Q), gap(0.07, Q), gap(0.08, Q), tie_rate(Q)] for Q in (Q0, 8000, 10154, 12000, 20000)]
r.table(["doses per a", "B-A at .05", "at .07", "at .08", "tie rate"], rows, [".0f", ".1f", ".1f", ".1f", ".4f"])
if MAIN:
    r.save(c.out("l_rates"))
    c.publish(rates_pv40_005=m.pv(1, 0.05, 40), rates_pv40_008=m.pv(1, 0.08, 40), rates_a40_005=m.annuity(0.05, 40),
              rates_a40_008=m.annuity(0.08, 40), rates_nominal_pv=nominal, rates_ignore_pv=1.0 / 1.05 ** 30)

# ------------------------------------------------------------------ d-lcoe
r = Report()
r.line("Levelized cost of a dose, cyclotron facility (A-1366; Chapter 5 inputs)")
r.kv("Chapter 5 capex B", CAP["B"], ".1f", "Mcu")
r.kv("fixed opex B", FIX["B"], ".1f", "Mcu/a")
r.kv("variable cost B", VAR["B"], ".1f", "cu/dose")
r.kv("life B", LIFE["B"], "d", "a")
r.kv("doses per a (Chapter 1 need via Chapter 5)", Q0, ".0f")
r.line()
# [start: lcoe]
def levelized_dose(r_, build, ramp, doses, capex, fixed, var, life):
    n_b, n_ops = len(build), life
    costs = [0.0] * (n_b + n_ops)
    units = [0.0] * (n_b + n_ops)
    for t, s in enumerate(build):
        costs[t] += s * capex * 1e6
    for k in range(n_ops):
        t = n_b + k
        q = doses * (ramp[k] if k < len(ramp) else 1.0)
        costs[t] += fixed * 1e6 + var * q
        units[t] = q
    return m.levelized(costs, units, r_)
# [end: lcoe]
rows = []
for rt in R3:
    # (a) Chapter 5's closed form; (b) the PV ratio, flat, capex at t = 0, operation t = 1..20
    a_ = m.cost_per_dose(CAP["B"], FIX["B"], VAR["B"], LIFE["B"], rt, Q0)
    flat = m.levelized([CAP["B"] * 1e6] + [FIX["B"] * 1e6 + VAR["B"] * Q0] * LIFE["B"], [0.0] + [Q0] * LIFE["B"], rt)
    build = levelized_dose(rt, c.CAM["build_profile"], [], Q0, CAP["B"], FIX["B"], VAR["B"], LIFE["B"])
    ramp = levelized_dose(rt, c.CAM["build_profile"], c.CAM["ramp"], Q0, CAP["B"], FIX["B"], VAR["B"], LIFE["B"])
    # the wrong denominator: undiscounted doses
    costs = [0.4 * CAP["B"] * 1e6, 0.6 * CAP["B"] * 1e6] + [FIX["B"] * 1e6 + VAR["B"] * Q0 * (c.CAM["ramp"][k] if k < 3 else 1.0) for k in range(LIFE["B"])]
    doses_all = [0.0, 0.0] + [Q0 * (c.CAM["ramp"][k] if k < 3 else 1.0) for k in range(LIFE["B"])]
    wrong = sum(cc / (1 + rt) ** t for t, cc in enumerate(costs)) / sum(doses_all)
    rows.append([rt, a_, flat, build, ramp, wrong])
r.table(["rate", "Ch5 closed", "PV ratio", "+ build", "+ ramp", "undisc. doses"], rows,
        ["", ".2f", ".2f", ".2f", ".2f", ".2f"])
r.line()
rt = 0.08
flat8 = rows[2][2]
r.kv("fixed share of the Chapter 5 cost at 0.08", (CAP["B"] * 1e6 * m.crf(rt, 20) + FIX["B"] * 1e6) / Q0 / rows[2][1], ".4f")
r.kv("capital part per dose at 0.08", CAP["B"] * 1e6 * m.crf(rt, 20) / Q0, ".2f", "cu")
r.kv("fixed opex part per dose", FIX["B"] * 1e6 / Q0, ".2f", "cu")
r.kv("variable part per dose", VAR["B"], ".2f", "cu")
r.line()
r.line("Break-even price: the constant L with NPV = 0, ramped project (r = 0.08)")
L8 = rows[2][4]
costs = [0.4 * CAP["B"] * 1e6, 0.6 * CAP["B"] * 1e6] + [FIX["B"] * 1e6 + VAR["B"] * Q0 * (c.CAM["ramp"][k] if k < 3 else 1.0) for k in range(LIFE["B"])]
doses_all = [0.0, 0.0] + [Q0 * (c.CAM["ramp"][k] if k < 3 else 1.0) for k in range(LIFE["B"])]
net = [L8 * q - cc for q, cc in zip(doses_all, costs)]
r.kv("levelized cost L", L8, ".4f", "cu/dose")
r.kv("NPV of (L x doses - costs)", m.npv(net, 0.08), ".6f", "cu")
r.kv("   in units of PV of costs", m.npv(net, 0.08) / sum(cc / 1.08 ** t for t, cc in enumerate(costs)), ".3e")
r.line()
r.line("Toy by hand: capex 100 at t = 0, cost 20 a year, 10 units a year, r = 0.1")
toy_c = [100.0, 20.0, 20.0, 20.0, 20.0]
toy_u = [0.0, 10.0, 10.0, 10.0, 10.0]
r.kv("PV of costs", sum(x / 1.1 ** t for t, x in enumerate(toy_c)), ".4f")
r.kv("PV of units", sum(x / 1.1 ** t for t, x in enumerate(toy_u)), ".4f")
r.kv("levelized cost per unit", m.levelized(toy_c, toy_u, 0.10), ".4f")
r.kv("simple average (100 + 80)/40", sum(toy_c) / sum(toy_u), ".4f")
if MAIN:
    r.save(c.out("l_lcoe"))
    c.publish(lcoe_flat_005=rows[0][2], lcoe_flat_007=rows[1][2], lcoe_flat_008=rows[2][2], lcoe_ramp_005=rows[0][4],
              lcoe_ramp_007=rows[1][4], lcoe_ramp_008=rows[2][4], lcoe_ch5_008=rows[2][1], lcoe_wrong_008=rows[2][5])

# ------------------------------------------------------------------ d-gbq
r = Report()
r.line("From the target to a delivered GBq (A-1366)")
T12 = c.HALF_LIFE_F18_MIN
cm = c.CAM
# [start: chain]
f_syn = m.decay_factor(cm["synthesis_min"] / 60.0, T12)
f_trn = m.decay_factor(cm["transport_h"], T12)
f_all = cm["decay_corrected_yield"] * f_syn * f_trn
# [end: chain]
r.kv("F-18 half-life (nuclear data)", T12, ".2f", "min")
r.kv("decay during synthesis (35 min)", f_syn, ".4f")
r.kv("decay-corrected synthesis yield", cm["decay_corrected_yield"], ".2f")
r.kv("decay during transport", f_trn, ".4f")
r.kv("delivered over end of bombardment", f_all, ".4f")
dose = cm["dose_MBq_at_injection"] / 1000.0
eob_dose = dose / f_all
r.kv("activity per dose at injection (Chapter 43)", dose, ".3f", "GBq")
r.kv("end-of-bombardment activity per dose", eob_dose, ".4f", "GBq")
r.kv("doses per a", Q0, ".0f")
r.kv("delivered activity per a", Q0 * dose, ".1f", "GBq")
r.kv("end-of-bombardment activity per a", Q0 * eob_dose, ".1f", "GBq")
r.kv("target-hours at 167 GBq per h", Q0 * eob_dose / cm["target_GBq_per_h"], ".2f", "h")
r.kv("target-hours at the 20000-dose capacity", cm["capacity_doses_per_a"] * eob_dose / cm["target_GBq_per_h"], ".2f", "h")
r.line()
r.line("Cost per delivered GBq at the Chapter 5 steady state (r = 0.08)")
c8 = m.cost_per_dose(CAP["B"], FIX["B"], VAR["B"], LIFE["B"], 0.08, Q0)
r.kv("cost per dose", c8, ".2f", "cu")
r.kv("cost per delivered GBq", c8 / dose, ".1f", "cu/GBq")
r.kv("cost per EOB GBq", c8 / eob_dose, ".1f", "cu/GBq")
r.line()
r.line("Transport time: the two bounds on the cost per delivered GBq")
rows = []
fixed_part = (CAP["B"] * 1e6 * m.crf(0.08, 20) + FIX["B"] * 1e6) / Q0
for th in (0.5, 1.0, 1.5, 2.0, 3.0, 4.0):
    f = cm["decay_corrected_yield"] * f_syn * m.decay_factor(th, T12)
    lo = (fixed_part + VAR["B"]) / dose
    hi = (fixed_part + VAR["B"] * f_all / f) / dose
    hi_all = c8 * f_all / f / dose
    rows.append([th, f, f_all / f, lo, hi, hi_all])
r.table(["h", "delivered/EOB", "EOB needed x", "all fixed", "variable only", "all prop."], rows,
        [".1f", ".4f", ".4f", ".1f", ".1f", ".1f"])
r.line()
r.line("Scanner electricity per exam: Chapter 52's FOUR kW figures, none averaged")
r.line("each read BY NAME from Chapter 52; the key is printed beside the load")
price = cm["electricity_cu_per_kWh"]
hrs = cm["scan_hours_per_exam"]
# [start: loads52]
SC = c.C52                                  # four DIFFERENT quantities, each read from Chapter 52
rows = [[f"scan average (elec.we_inputs.we5.scan_avg_kW)", SC["scan_avg_kW"], SC["scan_avg_kW"] * hrs * price],
        [f"effective (connected x demand {SC['demand_factor']:.1f})", SC["effective_kW"], SC["effective_kW"] * hrs * price],
        ["connected (elec.loads scanner P_kW)", SC["connected_kW"], SC["connected_kW"] * hrs * price],
        ["idle (elec.scanner.P_idle_kW)", SC["idle_kW"], SC["idle_kW"] * hrs * price]]
# [end: loads52]
r.table(["which load, and the key it comes from", "kW", "cu per exam"], rows, ["", ".1f", ".3f"])
r.kv("widest spread: connected minus scan average",
     (SC["connected_kW"] - SC["scan_avg_kW"]) * hrs * price, ".3f", "cu per exam")
r.kv("   as a share of the cost per dose", (SC["connected_kW"] - SC["scan_avg_kW"]) * hrs * price / c8, ".3e")
r.kv("the two Chapter 52 loads that are BOTH called average", f"{SC['connected_kW']:.1f} and {SC['scan_avg_kW']:.1f} kW")
r.kv("   the larger over the smaller", SC["connected_kW"] / SC["scan_avg_kW"], ".3f")
r.kv("   their spread as a share of the cost per dose",
     (SC["connected_kW"] - SC["scan_avg_kW"]) * hrs * price / c8, ".3e")
r.line()
r.line("Scanners behind the demand (IAEA planning figure 2000 scans per a)")
r.kv("scanners to deliver Q0 doses", Q0 / cm["scans_per_scanner_per_a"], ".3f")
DS43 = c.data.reg("ch43.demand_scenarios")
r.kv("Chapter 43 capacity figure", DS43["scanner_capacity_per_a"], ".0f")
r.kv("Chapter 43 planning figure", DS43["scanner_cap_planning"], ".0f")
r.kv("scanners at the Chapter 43 capacity figure", Q0 / DS43["scanner_capacity_per_a"], ".3f")
if MAIN:
    r.save(c.out("l_gbq"))
    c.publish(gbq_delivered_over_eob=f_all, gbq_eob_per_dose=eob_dose, gbq_cost_per_gbq=c8 / dose, gbq_target_h=Q0 * eob_dose / cm["target_GBq_per_h"],
              gbq_fixed_share=fixed_part / c8)

# ------------------------------------------------------------------ d-util
r = Report()
r.line("Utilisation and availability (A-1366; availability read from Chapter 66)")
A1 = c.H66["chain.fdg_available_one_crew"]["value"]
A2 = c.H66["chain.fdg_available_independent"]["value"]
F_ann = CAP["B"] * 1e6 * m.crf(0.08, 20) + FIX["B"] * 1e6
pb = VAR["A"]                                   # backup purchase price: Chapter 5's option A price
r.kv("annual fixed cost (capital + fixed opex)", F_ann / 1e6, ".4f", "Mcu")
r.kv("Chapter 66 chain.fdg_available_one_crew", A1, ".6f")
r.kv("Chapter 66 chain.fdg_available_independent", A2, ".6f")
r.kv("backup price (Chapter 5 option A purchase)", pb, ".0f", "cu/dose")
r.line()
# [start: util]
def cost_per_dose_served(D, A, F=F_ann, v=VAR["B"], pb=pb):
    """Own cyclotron makes the share A of the doses; the rest is bought."""
    return F / D + A * v + (1.0 - A) * pb
# [end: util]
rows = []
for D in (2000, 4310, 6000, 8000, 10154, 12000, 16000, 20000):
    rows.append([D, F_ann / D, cost_per_dose_served(D, 1.0), cost_per_dose_served(D, A1), cost_per_dose_served(D, A2),
                 VAR["A"] + (CAP["A"] * 1e6 * m.crf(0.08, 15) + FIX["A"] * 1e6) / D])
r.table(["doses", "fixed/D", "A = 1", "A one crew", "A indep.", "buy (opt. A)"], rows, [".0f", ".1f", ".1f", ".1f", ".1f", ".1f"])
r.line()
r.kv("elasticity of cost to doses at 4310 (A = 1)", -(F_ann / Q0) / cost_per_dose_served(Q0, 1.0), ".4f")
r.kv("at 12000", -(F_ann / 12000) / cost_per_dose_served(12000, 1.0), ".4f")
r.kv("cost change per 0.01 of availability at 4310", cost_per_dose_served(Q0, 0.96) - cost_per_dose_served(Q0, 0.95), ".3f", "cu/dose")
r.kv("   as a share of the cost per dose", (cost_per_dose_served(Q0, 0.96) - cost_per_dose_served(Q0, 0.95)) / cost_per_dose_served(Q0, 0.95), ".5f")
r.kv("cost change per 1 % more doses at 4310", cost_per_dose_served(Q0 * 1.01, A1) - cost_per_dose_served(Q0, A1), ".3f", "cu/dose")
r.kv("cost of the lost availability, one crew vs perfect", cost_per_dose_served(Q0, A1) - cost_per_dose_served(Q0, 1.0), ".3f", "cu/dose")
r.kv("   crew benefit (indep. vs one crew)", cost_per_dose_served(Q0, A1) - cost_per_dose_served(Q0, A2), ".3f", "cu/dose")
r.line()
r.line("Where the facility beats buying, with availability (own at A, backup at 320)")
rows = []
for A_ in (1.0, A1, 0.85, 0.70):
    # cost own = cost buy:  F/D + A v + (1-A) pb = pbuy + F_A/D  ->  D = (F - F_A)/(pb - A v - (1-A) pb)
    F_A = CAP["A"] * 1e6 * m.crf(0.08, 15) + FIX["A"] * 1e6
    D_star = (F_ann - F_A) / (pb - (A_ * VAR["B"] + (1 - A_) * pb))
    rows.append([A_, D_star])
r.table(["availability", "break-even doses"], rows, [".4f", ".0f"])
if MAIN:
    r.save(c.out("l_util"))
    c.publish(util_A1=A1, util_A2=A2, util_cost_A1=cost_per_dose_served(Q0, A1), util_cost_perfect=cost_per_dose_served(Q0, 1.0),
              util_per_point_avail=cost_per_dose_served(Q0, 0.96) - cost_per_dose_served(Q0, 0.95),
              util_elast_4310=-(F_ann / Q0) / cost_per_dose_served(Q0, 1.0), util_breakeven_A1=rows[1][1])

# ------------------------------------------------------------------ d-tornado
r = Report()
r.line("Sensitivity of the cost per dose of option B (A-1367)")
T = c.TOR
base_args = dict(capex=1.0, fixed=1.0, var=1.0, rate=0.08, life=20, demand=1.0, A=1.0)


def cpd(capex=1.0, fixed=1.0, var=1.0, rate=0.08, life=20, demand=1.0, A=A1):
    D = Q0 * demand
    F = CAP["B"] * capex * 1e6 * m.crf(rate, int(life)) + FIX["B"] * fixed * 1e6
    return F / D + A * VAR["B"] * var + (1.0 - A) * pb


base = cpd()
r.kv("base cost per dose (A = one crew)", base, ".2f", "cu")
r.line()
# [start: tornado]
lows, highs = {}, {}
KEY = {"capex": "capex", "fixed_opex": "fixed", "variable": "var",
       "demand": "demand"}
for name, key in KEY.items():
    lo, hi = T[name]
    lows[name], highs[name] = cpd(**{key: 1.0 + lo}), cpd(**{key: 1.0 + hi})
lows["rate"], highs["rate"] = cpd(rate=T["rate"][0]), cpd(rate=T["rate"][1])
lo, hi = T["life_a"]
lows["life_a"], highs["life_a"] = cpd(life=lo), cpd(life=hi)
lo, hi = T["availability"]
lows["availability"], highs["availability"] = cpd(A=lo), cpd(A=hi)
# [end: tornado]
rows = sorted(([k, lows[k], highs[k], abs(highs[k] - lows[k])] for k in lows), key=lambda x: -x[3])
r.table(["input", "cost at low", "cost at high", "swing"], rows, ["", ".1f", ".1f", ".1f"])
r.line()
r.table(["input range", "low", "high"], [[k, v[0], v[1]] for k, v in T.items()], ["", "", ""])
r.line()
sum_up = sum(max(highs[k], lows[k]) - base for k in lows)
sum_dn = sum(min(highs[k], lows[k]) - base for k in lows)
allhigh = cpd(capex=1 + T["capex"][1], fixed=1 + T["fixed_opex"][1], var=1 + T["variable"][1], rate=T["rate"][1], life=T["life_a"][0],
              demand=1 + T["demand"][0], A=T["availability"][0])
alllow = cpd(capex=1 + T["capex"][0], fixed=1 + T["fixed_opex"][0], var=1 + T["variable"][0], rate=T["rate"][0], life=T["life_a"][1],
             demand=1 + T["demand"][1], A=T["availability"][1])
r.kv("sum of the one-at-a-time upward swings", sum_up, ".1f", "cu")
r.kv("all inputs at their worst together", allhigh - base, ".1f", "cu")
r.kv("interaction (joint minus sum)", allhigh - base - sum_up, ".1f", "cu")
r.kv("sum of the one-at-a-time downward swings", sum_dn, ".1f", "cu")
r.kv("all inputs at their best together", alllow - base, ".1f", "cu")
r.line()
# global: triangular inputs, mode at the base value
n = int(c.WI["tornado_mc_n"])
rng = np.random.default_rng(int(c.WI["tornado_seed"]))
tri = lambda lo, mo, hi: rng.triangular(lo, mo, hi, n)
X = {"capex": tri(1 + T["capex"][0], 1.0, 1 + T["capex"][1]), "fixed": tri(1 + T["fixed_opex"][0], 1.0, 1 + T["fixed_opex"][1]),
     "var": tri(1 + T["variable"][0], 1.0, 1 + T["variable"][1]), "rate": tri(T["rate"][0], c.RT["high"], T["rate"][1]),
     "life": np.rint(tri(T["life_a"][0], 20.0, T["life_a"][1])), "demand": tri(1 + T["demand"][0], 1.0, 1 + T["demand"][1]),
     "A": tri(T["availability"][0], A1, T["availability"][1])}
D = Q0 * X["demand"]
crf_v = np.where(X["rate"] > 0, X["rate"] / (1.0 - (1.0 + X["rate"]) ** (-X["life"])), 1.0 / X["life"])
Y = (CAP["B"] * X["capex"] * 1e6 * crf_v + FIX["B"] * X["fixed"] * 1e6) / D + X["A"] * VAR["B"] * X["var"] + (1.0 - X["A"]) * pb


def ranks(a):
    o = np.argsort(a, kind="stable")
    rk = np.empty(len(a))
    rk[o] = np.arange(len(a))
    return rk


ry = ranks(Y)
rows = []
for k, v in X.items():
    rho_s = float(np.corrcoef(ranks(v), ry)[0, 1])
    rows.append([k, rho_s, rho_s ** 2])
rows.sort(key=lambda x: -x[2])
r.line(f"Joint draw: triangular, mode at base; n = {n}; seed {int(c.WI['tornado_seed'])}")
mean, se = m.mean_se(Y)
p10, s10 = m.quantile_batches(Y, 0.1, 20)
p50, s50 = m.quantile_batches(Y, 0.5, 20)
p90, s90 = m.quantile_batches(Y, 0.9, 20)
r.kv("mean cost per dose", mean, ".2f", "cu")
r.kv("   standard error of the mean", se, ".3f", "cu")
r.kv("sd", float(Y.std(ddof=1)), ".2f", "cu")
r.kv("P10", p10, ".2f", "cu")
r.kv("   standard error of P10", s10, ".3f", "cu")
r.kv("P50", p50, ".2f", "cu")
r.kv("P90", p90, ".2f", "cu")
r.kv("   standard error of P90", s90, ".3f", "cu")
r.kv("mean over the base case", mean / base, ".4f")
r.line()
r.table(["input", "Spearman rho", "rho^2"], rows, ["", ".4f", ".4f"])
r.kv("sum of rho^2", sum(x[2] for x in rows), ".4f")
if MAIN:
    r.save(c.out("l_tornado"))
    c.publish(tor_base=base, tor_mean=mean, tor_p10=p10, tor_p90=p90, tor_p90_se=s90, tor_demand_swing=abs(highs["demand"] - lows["demand"]),
              tor_interaction=allhigh - base - sum_up, tor_allhigh=allhigh - base, tor_sum_up=sum_up)
