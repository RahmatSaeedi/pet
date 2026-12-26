r"""Lessons d-reliab and d-access: patients lost in A and B for each availability the book holds (the register's,
the inherent one, Chapter 66's chain with one crew and with two, Chapter 5's records), the Lu-177 threshold for
the reactor against two suppliers with the reactor availability on Chapter 66's basis, and how large the
isotope-supply difference is next to the scanner shortfall.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch71/l_reliab.py"""
import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN

doses, per_day = float(c.C5.fdg_need_per_year()), float(c.C5.fdg_need_per_year()) / c.WORK_DAYS
WD, BETA = c.WORK_DAYS, c.BETA
reg_a, cyc_a = c.AVAIL["regional_supplier"], c.AVAIL["onsite_cyclotron"]

# ---------------------------------------------------------------- the availabilities the book holds
mtbf, mttr = c.data.reg("ram.cyclotron_mtbf_d"), c.data.reg("ram.cyclotron_mttr_d")
a_inh = c.ho(66, "ram.availability_inherent")
a_1crew = c.ho(66, "chain.fdg_available_one_crew")
a_2crew = c.ho(66, "chain.fdg_available_independent")
a_hiMTTR = c.M5.availability_from_mtbf(mtbf, mttr[2])
a_loMTTR = c.M5.availability_from_mtbf(mtbf, mttr[0])
n_rec, k_rec = c.data.reg("supply_market.delivery_records")
_, p5, _ = c.M5.beta_posterior(n_rec, k_rec)

r = Report()
r.line("Patients without FDG per year (Chapter 1 need / 250 working days)")
r.kv("FDG patients per working day", per_day, ".2f")
r.line()
# [start: lost]
def lost_A(a_sup):
    return m.lost_per_year(m.two_with_ccf(a_sup, BETA), per_day, WD)

def lost_B(a_cyc, a_sup):
    return m.lost_per_year(m.parallel([a_cyc, a_sup]), per_day, WD)
# [end: lost]
w2 = {k: v for k, _, _, v in c.W2.solve()[2]}                 # Chapter 5's own program, patients/a
r.table(["quantity", "this chapter", "Chapter 5 program"],
        [["A: two suppliers, CCF", lost_A(reg_a), w2["2 identical suppliers, CCF"]],
         ["B: cyclotron + backup", lost_B(cyc_a, reg_a), w2["cyclotron + regional backup"]]],
        ["", ".4f", ".4f"])
r.line()
cyc_cases = [("register (A-083)", cyc_a), ("inherent, 40 d / 1.2 d (Ch 66 key)", a_inh),
             ("Ch 66 FDG line, one crew", a_1crew), ("Ch 66 FDG line, own crews", a_2crew),
             ("MTTR 3.0 d (Ch 5 high)", a_hiMTTR), ("MTTR 0.5 d (Ch 5 low)", a_loMTTR)]
rows = []
for name, a in cyc_cases:
    rows.append([name, a, (1 - m.parallel([a, reg_a])) * WD, lost_B(a, reg_a)])
r.line("B with the supplier at its register availability, the cyclotron chain varied")
r.table(["cyclotron-side availability", "avail.", "days lost/a", "patients/a"], rows, ["", ".5f", ".3f", ".2f"])
r.line()
rows = []
for name, a in (("register", reg_a), ("records, posterior 5 %", p5)):
    rows.append([name, a, lost_A(a), lost_B(cyc_a, a), lost_B(a_1crew, a)])
r.line("the supplier availability varied (A uses it twice, with CCF)")
r.table(["supplier availability", "avail.", "A lost", "B lost", "B (1 crew)"], rows, ["", ".4f", ".2f", ".2f", ".2f"])
r.line()
worst_B = lost_B(a_hiMTTR, p5)
r.kv("B, worst corner (MTTR 3 d, supplier p5)", worst_B, ".2f", "pat/a")
r.kv("A, supplier at posterior 5 %", lost_A(p5), ".2f", "pat/a")
r.kv("A (register) over B (worst corner)", lost_A(reg_a) / worst_B, ".2f")
r.kv("target: days without FDG per year, at most", 1, "d")
r.table(["B case", "days lost/a", "meets target"],
        [[n, (1 - m.parallel([a, reg_a])) * WD, "yes" if (1 - m.parallel([a, reg_a])) * WD <= 1.0 else "no"] for n, a in cyc_cases],
        ["", ".3f", ""])
r.kv("B, Ch 66 one crew, supplier p5, days/a", (1 - m.parallel([a_1crew, p5])) * WD, ".3f")
r.kv("B, MTTR 3 d, register supplier, days/a", (1 - m.parallel([a_hiMTTR, reg_a])) * WD, ".3f")
r.line()

# ---------------------------------------------------------------- Lu-177: reactor against two suppliers
r.line("Lu-177 weekly supply: the reactor availability on three bases")
a_s = c.SUPPLIER_WEEK
a_pair = m.two_with_ccf(a_s, BETA)
thr = m.reactor_weekly_threshold(a_s, a_pair)
Rr = c.data.reg("ops66.chain")["reactor"]
a_R_unpl = c.M5.availability_from_mtbf(Rr["mtbf_d"], Rr["mttr_d"])
planned_d = c.ho(66, "schedule.planned_outage_days_per_year")
SCH66 = c.data.reg("ops66.schedule")   # shared outage 7 d, 52 weeks: the WEEKS basis of Chapter 66
a_planned = 1.0 - planned_d / SCH66["shared_outage_d"] / SCH66["weeks"]
a_R_week66 = a_R_unpl * a_planned
a_line66 = c.ho(66, "chain.reactor_product_available_one_crew")
a_line_week = a_line66 * a_planned
therapy = float(c.FCR["therapy_doses_per_a"])
per_week = therapy / 52.0
r.kv("supplier weekly availability", a_s, ".3f")
r.kv("two suppliers with CCF, weekly", a_pair, ".5f")
r.kv("weekly reactor availability at the tie", thr, ".4f")
r.line()
cases = [("Chapter 5 weekly (A-083)", c.REACTOR_WEEK),
         ("Ch 66 R unit, unplanned only", a_R_unpl),
         ("... x planned-outage share", a_R_week66),
         ("Ch 66 line R,S,T, 1 crew", a_line66),
         ("... x planned-outage share", a_line_week)]
rows = []
for name, a in cases:
    comb = m.parallel([a, a_s])
    rows.append([name, a, comb, (1 - comb) * 52 * per_week, "yes" if a >= thr else "no"])
r.table(["reactor basis", "a_r", "+ supplier", "lost/a", "a_r>=tie"], rows, ["", ".4f", ".5f", ".2f", ""])
r.kv("two suppliers (CCF): doses lost a year", (1 - a_pair) * 52 * per_week, ".2f")
r.kv("one supplier: doses lost a year", (1 - a_s) * 52 * per_week, ".2f")
r.kv("planned outage per year", planned_d, ".3f", "d")
r.kv("planned-outage share of the weeks", 1.0 - a_planned, ".5f")
r.kv("therapy doses per year", therapy, ".0f")
r.line()

# ---------------------------------------------------------------- the size of the supply effect against the scanner gap
need_all = c.NEED_ALL
cap = c.FLEET_CAP
gap = need_all - cap
dlost = lost_A(reg_a) - lost_B(cyc_a, reg_a)
r.line("The supply effect beside the scanner shortfall (Chapter 1's fleet)")
r.kv("need, all tracers, scans a year", need_all, ".1f")
r.kv("opening fleet capacity, scans a year", cap, ".0f")
r.kv("shortfall no isotope option removes", gap, ".1f")
r.kv("A minus B patients lost a year", dlost, ".2f")
r.kv("that difference over the shortfall", dlost / gap, ".4f")
r.kv("A patients lost over need", lost_A(reg_a) / need_all, ".4f")
r.line()
# hospital reach: the decay factor to the first injection at each hospital, by product made on the campus
rows, fmax, t_tr, v_c = c._in_chapter(5, c.load(5, "we1_hospitals").solve)
r.table(["hospital", "km", "F-18 factor", "within cap 5"], [[x[0], x[1], x[3], "yes" if x[3] <= fmax else "no"] for x in rows], ["", "d", ".2f", ""])
if MAIN:
    r.save(c.out("l_reliab"))
    c.publish(rel_lostA=lost_A(reg_a), rel_lostB=lost_B(cyc_a, reg_a), rel_lostB_1crew=lost_B(a_1crew, reg_a),
              rel_lostB_worst=worst_B, rel_lostA_p5=lost_A(p5), rel_thr_week=thr, rel_Rweek66=a_R_week66,
              rel_pair_week=a_pair, rel_gap=gap, rel_dlost=dlost, rel_per_day=per_day, rel_p5=p5,
              rel_Rline_week=a_line_week, rel_lu_lost_pair=(1 - a_pair) * 52 * per_week)
