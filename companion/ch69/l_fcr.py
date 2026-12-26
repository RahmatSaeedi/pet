r"""Lessons d-fcr, d-alloc, d-level, d-decom and d-maint: the OECD-NEA full-cost-recovery equation, allocation of
joint costs, amortisation and the level playing field, the decommissioning provision and the economics of a
maintenance policy and a shared spares pool (A-1368 ... A-1370).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch69/l_fcr.py"""
import json
import math
import os

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
R3 = [c.RT["low"], c.RT["mid"], c.RT["high"]]
CAPC, LIFEC = c.C5["capex"]["C"], c.C5["life"]["C"]
F = c.FCR
FIXC = c.C5["fixed"]["C"]
MISS = F["missions"]

# ------------------------------------------------------------------ d-fcr
r = Report()
r.line("Full cost of the reactor's irradiation service, NEA elements A to E (A-1368)")
r.kv("Chapter 5 reactor capex C", CAPC, ".1f", "Mcu")
r.kv("life", LIFEC, "d", "a")
r.kv("fixed lines B + C + E", F["reactor_overhead_Mcu_per_a"] + F["reactor_operations_Mcu_per_a"] + F["reactor_specific_Mcu_per_a"], ".1f", "Mcu/a")
r.kv("Chapter 5 fixed opex C", FIXC, ".1f", "Mcu/a")
r.line()
L_liab = F["liability_fraction_of_capex"] * CAPC
# [start: elements]
def elements(rt):
    A_ = CAPC * m.crf(rt, LIFEC)  # capital: annuity over the life
    B_ = F["reactor_overhead_Mcu_per_a"]  # general overhead
    C_ = F["reactor_operations_Mcu_per_a"]                        # operations
    D_ = L_liab * m.sinking_over_liability(rt, LIFEC)
    # decommissioning provision
    E_ = F["reactor_specific_Mcu_per_a"]  # specific to the irradiation service
    return A_, B_, C_, D_, E_
# [end: elements]
rows = []
for rt in R3:
    A_, B_, C_, D_, E_ = elements(rt)
    rows.append([rt, A_, B_, C_, D_, E_, A_ + B_ + C_ + D_ + E_, D_ / (A_ + B_ + C_ + D_ + E_)])
r.table(["rate", "A cap.", "B ovh.", "C ops", "D decom.", "E spec.", "full cost", "D share"], rows,
        ["", ".3f", ".3f", ".3f", ".4f", ".3f", ".3f", ".4f"])
r.line()
r.kv("liability L = 0.20 x capex", L_liab, ".2f", "Mcu")
r.kv("Chapter 5's printed reactor annual cost", c.read_kv("companion/ch05/expected/we5_lcod.txt", "reactor annual cost (C), million"), ".1f", "Mcu/a")
A8, B8, C8, D8, E8 = elements(0.08)
r.kv("this chapter, elements A + B + C + E at 0.08", A8 + B8 + C8 + E8, ".3f", "Mcu/a")
r.kv("D added by full-cost recovery at 0.08", D8, ".4f", "Mcu/a")
r.kv("D over the Chapter 5 annual cost", D8 / (A8 + B8 + C8 + E8), ".4f")
r.line()
r.line("NEA equation w A + x B + y C + z D + E = full cost, therapy mission")
r.line("(element keys: A and D by space-time, B by revenue, C by operating hours)")
w, x, y, z = F["key_space_time"][0], F["key_revenue"][0], F["key_hours"][0], F["key_space_time"][0]
full_th = {}
rows = []
for rt in R3:
    A_, B_, C_, D_, E_ = elements(rt)
    tot = w * A_ + x * B_ + y * C_ + z * D_ + E_
    full_th[rt] = tot
    rows.append([rt, w * A_, x * B_, y * C_, z * D_, E_, tot])
r.table(["rate", "w A", "x B", "y C", "z D", "E", "therapy"], rows, ["", ".3f", ".3f", ".3f", ".4f", ".3f", ".3f"])
r.kv("w, x, y, z", f"{w:.2f}, {x:.2f}, {y:.2f}, {z:.2f}")
r.line()
GBq = F["therapy_doses_per_a"] * F["therapy_GBq_per_dose"]
r.kv("therapy doses per a", F["therapy_doses_per_a"], "d")
r.kv("therapy activity per a (7.0 GBq per dose)", GBq, ".0f", "GBq")
for rt in R3:
    r.kv(f"cost per therapy dose at {rt}", full_th[rt] * 1e6 / F["therapy_doses_per_a"], ".0f", "cu")
r.kv("Chapter 5 all-on-therapy cost per dose (37.8 Mcu)", 37.8e6 / F["therapy_doses_per_a"], ".0f", "cu")
r.kv("ratio of the element-keyed cost to that", full_th[0.08] / 37.8, ".4f")
if MAIN:
    r.save(c.out("l_fcr"))
    c.publish(fcr_total_008=A8 + B8 + C8 + D8 + E8, fcr_D_008=D8, fcr_therapy_008=full_th[0.08], fcr_therapy_005=full_th[0.05],
              fcr_per_dose_008=full_th[0.08] * 1e6 / F["therapy_doses_per_a"])

# ------------------------------------------------------------------ d-alloc
r = Report()
r.line("Allocating the joint cost to four missions: the key decides (A-1368)")
A_, B_, C_, D_, E_ = elements(0.08)
tot = A_ + B_ + C_ + D_ + E_
shared = A_ + B_ + C_ + D_
keys = {"space-time": F["key_space_time"], "revenue": F["key_revenue"], "hours": F["key_hours"], "equal": [0.25] * 4}
# [start: alloc]
def by_key(key):
    return [shared * k / sum(key) for k in key]
def nea_style():
    parts = [m.allocate(A_, F["key_space_time"]),
             m.allocate(B_, F["key_revenue"]),
             m.allocate(C_, F["key_hours"]),
             m.allocate(D_, F["key_space_time"])]
    return [sum(p[i] for p in parts) for i in range(4)]
# [end: alloc]
cols = {k: by_key(v) for k, v in keys.items()}
cols["element keys"] = nea_style()
rows = []
for i, mis in enumerate(MISS):
    rows.append([mis] + [cols[k][i] + (E_ if i == 0 else 0.0) for k in ("space-time", "revenue", "hours", "equal", "element keys")])
rows.append(["sum"] + [sum(cols[k]) + E_ for k in ("space-time", "revenue", "hours", "equal", "element keys")])
r.table(["mission", "space-time", "revenue", "hours", "equal", "element"], rows, ["", ".3f", ".3f", ".3f", ".3f", ".3f"])
r.line()
r.kv("full cost at 0.08 (A+B+C+D+E)", tot, ".4f", "Mcu/a")
r.kv("largest |sum - full cost| over the five keys", max(abs(sum(cols[k]) + E_ - tot) for k in cols), ".2e", "Mcu")
r.line()
th = [cols[k][0] + E_ for k in cols]
r.kv("therapy mission, lowest of the five", min(th), ".3f", "Mcu/a")
r.kv("therapy mission, highest of the five", max(th), ".3f", "Mcu/a")
r.kv("highest over lowest", max(th) / min(th), ".4f")
r.kv("therapy cost per GBq, lowest", min(th) * 1e6 / GBq, ".0f", "cu")
r.kv("therapy cost per GBq, highest", max(th) * 1e6 / GBq, ".0f", "cu")
r.line()
r.line("A customer leaves: the silicon mission (key space-time) stops")
keep = [k for i, k in enumerate(F["key_space_time"]) if MISS[i] != "ntd_silicon"]
new = [shared * k / sum(keep) for k in keep]
r.kv("therapy share before", F["key_space_time"][0], ".3f")
r.kv("therapy share after", keep[0] / sum(keep), ".4f")
r.kv("therapy cost before (incl. E)", cols["space-time"][0] + E_, ".4f", "Mcu/a")
r.kv("therapy cost after (incl. E)", new[0] + E_, ".4f", "Mcu/a")
r.kv("rise", (new[0] + E_) / (cols["space-time"][0] + E_) - 1, ".4f")
r.kv("total recovered after (fixed cost unchanged)", sum(new) + E_, ".4f", "Mcu/a")
r.line()
r.line("The convex family: therapy share s on the line between two keys")
rows = []
for lam in (0.0, 0.25, 0.5, 0.75, 1.0):
    s = (1 - lam) * F["key_space_time"][0] + lam * F["key_revenue"][0]
    rows.append([lam, s, shared * s + E_])
r.table(["weight on revenue", "share", "therapy Mcu/a"], rows, [".2f", ".4f", ".4f"])
if MAIN:
    r.save(c.out("l_alloc"))
    c.publish(alloc_ratio=max(th) / min(th), alloc_min=min(th), alloc_max=max(th), alloc_after_rise=(new[0] + E_) / (cols["space-time"][0] + E_) - 1)

# ------------------------------------------------------------------ d-level
r = Report()
r.line("NEA 6985 example: 250 over 40 a against 31 over 5 a (sec. 10, p. 115)")
nw, nl, ow, ol = c.NEA["new_Mmoney"], c.NEA["new_life_a"], c.NEA["old_Mmoney"], c.NEA["old_life_a"]
# [start: level]
def annual(amount, life, rt):
    return amount * m.crf(rt, life)
# [end: level]
rows = []
for rt in (0.0, 0.03, 0.05, 0.07, 0.08):
    a, b = annual(nw, nl, rt), annual(ow, ol, rt)
    rows.append([rt, a, b, a / b, nw * m.crf(rt, nl) / m.crf(rt, ol)])
r.table(["rate", "new per a", "old per a", "new/old", "old equiv. Mmoney"], rows, [".2f", ".4f", ".4f", ".3f", ".2f"])
r.line()
r.kv("straight line, new (250/40)", nw / nl, ".4f", "per a")
r.kv("straight line, old (31/5)", ow / ol, ".4f", "per a")
r.kv("difference, straight line", nw / nl - ow / ol, ".4f", "per a")
r.line()
r.line("Life over which 31 costs the same per year as the new 250/40")
for rt in (0.03, 0.05, 0.07, 0.08):
    target = annual(nw, nl, rt)
    f = lambda n: ow * m.crf(rt, n) - target
    lo, hi = 0.2, 40.0
    if f(lo) * f(hi) > 0:
        r.kv(f"  rate {rt}", "no life reaches it")
        continue
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    r.kv(f"  rate {rt}: life of the 31", 0.5 * (lo + hi), ".3f", "a")
r.line()
r.line("The same example with the old plant's remaining life 10 a instead of 5")
for rt in (0.0, 0.05, 0.08):
    r.kv(f"  rate {rt}: new / old", annual(nw, nl, rt) / annual(ow, 10, rt), ".3f")
if MAIN:
    r.save(c.out("l_level"))
    c.publish(level_ratio_0=annual(nw, nl, 0.0) / annual(ow, ol, 0.0), level_ratio_005=annual(nw, nl, 0.05) / annual(ow, ol, 0.05),
              level_ratio_008=annual(nw, nl, 0.08) / annual(ow, ol, 0.08), level_equiv_008=nw * m.crf(0.08, nl) / m.crf(0.08, ol))

# ------------------------------------------------------------------ d-decom
r = Report()
r.line("The decommissioning provision as a cost element (A-1368; Ch 68 basis)")
r.kv("liability point estimate L", L_liab, ".2f", "Mcu")
r.line()
rows = []
for rt in R3:
    ratio = m.sinking_over_liability(rt, 40)
    rows.append([rt, ratio, L_liab * ratio, m.pv(L_liab, rt, 40), m.pv(1.0, rt, 40)])
r.table(["rate", "P/L", "P Mcu/a", "PV of L", "pv factor"], rows, ["", ".6f", ".4f", ".3f", ".5f"])
r.line()
r.line("Funding to a confidence level: lognormal liability, median L (sigma 0.35)")
rows = []
for sig, nm in ((0.35, "Chapter 68 sigma 0.35"),):
    for p in (0.5, 0.8, 0.9):
        fac = math.exp(sig * m.Phiinv(p))
        rows.append([p, fac, L_liab * fac, L_liab * fac * m.sinking_over_liability(0.05, 40), L_liab * fac * m.sinking_over_liability(0.08, 40)])
r.table(["P", "factor", "target Mcu", "P at 0.05", "P at 0.08"], rows, [".2f", ".4f", ".3f", ".4f", ".4f"])
r.line()
r.line("Agreement with Chapter 68 (rate 0.05, T = 40)")
r.kv("P90 factor exp(0.35 z90), used above", math.exp(0.35 * m.Phiinv(0.9)), ".4f")
real = 0.03
bal = m.sinking_over_liability(0.05, 40) * ((1 + real) ** 40 - 1) / real
r.kv("balance at 40 a if the real return is 0.03", bal, ".6f", "of L")
r.kv("shortfall", 1.0 - bal, ".6f", "of L")
r.kv("Chapter 68 fund.shortfall_over_liability.low_realised_rate", c.H68["fund.shortfall_over_liability.low_realised_rate"]["value"], ".6f")
r.line()
r.line("Delaying the start of funding by k years (rate 0.05, liability due at 40 a)")
rows = []
for k in (0, 5, 10, 20, 30):
    P = m.sinking_over_liability(0.05, 40 - k)
    rows.append([k, P, P / m.sinking_over_liability(0.05, 40)])
r.table(["k years late", "P/L", "ratio to k = 0"], rows, ["", ".6f", ".4f"])
r.line()
r.line("Never started against started-but-under-earning (Chapter 68's review table)")
r.line("Both are the SAME formula at the review date; what differs is the BALANCE")
r.line("already in the fund.  A fund that never started has a balance of zero.")
# [start: delaykind]
R_, T_ = 0.05, 40


def raise_vs_plan(k, q):
    """Payment raise at a review in year k when the first k years earned q, not R_ (balance > 0)."""
    Pp = m.sinking_over_liability(R_, T_)                  # the planned payment, per unit L
    bal = Pp * (k if q == 0 else ((1 + q) ** k - 1) / q)   # balance at k, per unit L
    need = 1.0 - bal * (1 + R_) ** (T_ - k)                # still to build, per unit L
    return need * m.sinking_over_liability(R_, T_ - k) / Pp


def never_started(k):
    """The same quantity with a balance of ZERO: this chapter's delay factor."""
    return m.sinking_over_liability(R_, T_ - k) / m.sinking_over_liability(R_, T_)
# [end: delaykind]


rows = []
for k in (5, 10, 20, 30):
    rows.append([k, never_started(k), raise_vs_plan(k, 0.03), raise_vs_plan(k, 0.0),
                 raise_vs_plan(k, -0.99),
                 never_started(k) / raise_vs_plan(k, 0.03)])
r.table(["k", "never started", "earned 0.03", "earned 0.00", "lost 99 %", "never/0.03"],
        rows, ["", ".4f", ".4f", ".4f", ".4f", ".3f"])
r.line("So on the POST-REVIEW INSTALMENT -- and on that quantity only -- never")
r.line("starting is strictly worse than any realised return above -1, and no")
r.line("crossover exists: the zero balance is the attained maximum.")
r.line()
r.line("NAME THE QUANTITY (D-915): the ranking REVERSES on total cash and on")
r.line("present value.  Same four scenarios at k = 10, per unit of liability:")
# [start: whichquantity]
def outlay_and_pv(q):
    """Total cash paid over the whole 40 a, and its PV at the project rate, per unit L.

    q = None is the fund that never started: no instalment before the review.
    """
    s_fwd = m.sinking_over_liability(R_, T_ - k10)
    if q is None:
        paid_each, Pn = 0.0, s_fwd
    else:
        paid_each = m.sinking_over_liability(R_, T_)
        Pn = raise_vs_plan(k10, q) * paid_each
    total = paid_each * k10 + Pn * (T_ - k10)
    pv = (sum(paid_each / (1 + R_) ** t for t in range(1, k10 + 1))
          + sum(Pn / (1 + R_) ** t for t in range(k10 + 1, T_ + 1)))
    return total, pv
# [end: whichquantity]


k10 = 10
rows = []
for nm, q in (("never started", None), ("earned 0.03", 0.03),
              ("earned 0.00", 0.0), ("lost 99 % a year", -0.99)):
    tot, pv = outlay_and_pv(q)
    fwd = never_started(k10) if q is None else raise_vs_plan(k10, q)
    rows.append([nm, fwd, tot, pv])
r.table(["scenario", "fwd instalment", "total cash", "PV at 0.05"],
        rows, ["", ".4f", ".5f", ".5f"])
WHICHQ = {"k": k10, "rate": R_, "T": T_,
          "rows": [{"scenario": nm, "fwd": fw, "cash": ct, "pv": pv} for nm, fw, ct, pv in rows]}
r.line("On PV the fund that NEVER STARTED is the CHEAPEST of the four, and the")
r.line("reason is an identity: a sinking fund earning exactly the discount rate")
r.line("is PV-NEUTRAL, because (P/L) x a(r,T) = (1+r)^-T for every T.")
r.kv("   (P/L) x a(0.05, 40)", m.sinking_over_liability(R_, T_) * m.annuity(R_, T_), ".11f")
r.kv("   pv(1, 0.05, 40), the same number", m.pv(1, R_, T_), ".11f")
r.line("So pre-funding at 0.03 while discounting at 0.05 DESTROYS value: the")
r.line("fund grows slower than the money would have been discounted.")
# the two break-even balances, by bisection on the balance in units of the planned instalment
_P0 = m.sinking_over_liability(R_, T_)
_s30 = m.sinking_over_liability(R_, T_ - k10)


def _tot_of_balance(bu):
    Pn = (1.0 - bu * _P0 * (1 + R_) ** (T_ - k10)) * _s30
    return k10 * _P0 + Pn * (T_ - k10)


def _pv_of_balance(bu):
    Pn = (1.0 - bu * _P0 * (1 + R_) ** (T_ - k10)) * _s30
    return (sum(_P0 / (1 + R_) ** t for t in range(1, k10 + 1))
            + sum(Pn / (1 + R_) ** t for t in range(k10 + 1, T_ + 1)))


for _nm, _f, _targ in (("total cash", _tot_of_balance, _s30 * (T_ - k10)),
                       ("PV at 0.05", _pv_of_balance, m.pv(1, R_, T_))):
    _lo2, _hi2 = 0.0, 40.0
    for _ in range(90):
        _m2 = 0.5 * (_lo2 + _hi2)
        if _f(_m2) > _targ:
            _lo2 = _m2
        else:
            _hi2 = _m2
    r.kv(f"balance tying never-starting on {_nm}, in instalments",
         0.5 * (_lo2 + _hi2), ".4f")
r.line("The PV tie needs the balance a fund earning EXACTLY 0.05 would hold, so")
r.line("on PV every fund earning less than the discount rate loses -- including")
r.line("one earning zero.  The cash tie needs only better than -0.1617 a year.")
r.line("NOT MODELLED, and a fund manager would ask it: keeping the ten")
r.line("instalments and investing them OUTSIDE the fund at the project rate.")
r.line()
r.kv("Chapter 68's published raise at a review in year 10", 0.072 + 1.0, ".4f")
r.kv("   this chapter's raise_vs_plan(10, 0.03)", raise_vs_plan(10, 0.03), ".4f")
r.kv("Chapter 68's published raise at year 20", 0.497 + 1.0, ".4f")
r.kv("   this chapter's raise_vs_plan(20, 0.03)", raise_vs_plan(20, 0.03), ".4f")
_lo, _hi = 1.0, 39.0
for _ in range(80):                 # how many years of earning 0.03 equal a 5-year late start
    _mid = 0.5 * (_lo + _hi)
    if raise_vs_plan(_mid, 0.03) < never_started(5):
        _lo = _mid
    else:
        _hi = _mid
r.kv("years of earning 0.03 that cost as much as a 5-year late start", 0.5 * (_lo + _hi), ".2f", "a")
r.line()
r.line("Funded by a level payment against rising payments (growth g = 0.02 a year)")
g = 0.02
T = 40
# payments P0 (1+g)^(t-1), t = 1..T, balance = L
fv = sum((1 + g) ** (t - 1) * 1.05 ** (T - t) for t in range(1, T + 1))
P0 = 1.0 / fv
r.kv("level payment P/L", m.sinking_over_liability(0.05, 40), ".6f")
r.kv("first payment of the rising schedule P0/L", P0, ".6f")
r.kv("last payment of the rising schedule", P0 * (1 + g) ** (T - 1), ".6f", "of L")
r.kv("sum of rising payments over level sum", P0 * sum((1 + g) ** (t - 1) for t in range(1, T + 1)) / (m.sinking_over_liability(0.05, 40) * T), ".4f")
if MAIN:
    r.save(c.out("l_decom"))
    c.publish(decom_P_005=m.sinking_over_liability(0.05, 40) * L_liab, decom_P90_005=L_liab * math.exp(0.35 * m.Phiinv(0.9)) * m.sinking_over_liability(0.05, 40),
              decom_late10_ratio=m.sinking_over_liability(0.05, 30) / m.sinking_over_liability(0.05, 40), decom_shortfall=1.0 - bal)
    # the three-quantity table feeds a GENERATED fragment (D-013): never hand-typed
    with open(os.path.join(c.HERE, "expected", "whichquantity.json"), "w",
              encoding="utf-8", newline=chr(10)) as _fh:
        json.dump(WHICHQ, _fh, indent=1, sort_keys=True)
        _fh.write(chr(10))

# ------------------------------------------------------------------ d-maint
r = Report()
r.line("The cost of a maintenance policy and of a shared spares pool (A-1370)")
M = c.MNT
BT = c.data.reg("psa.bathtub")
eta, kk = BT["weibull_eta_h"], BT["weibull_k"]
cf = c.data.reg("ops66.policy")["cost_ratio"]
T0 = c.M66.age_opt(eta, kk, cf)[0]
r.kv("Weibull scale (Chapter 38)", eta, ".0f", "h")
r.kv("Weibull shape (Chapter 38)", kk, ".2f")
r.kv("cost ratio failure / preventive (Chapter 66)", cf, ".1f")
r.kv("Chapter 66's optimum age", T0, ".1f", "h")
r.kv("Chapter 66 key policy.optimal_age_h", c.H66["policy.optimal_age_h"]["value"], ".1f", "h")
r.line()
rows = []
for rt in (0.0001, 0.05, 0.07, 0.08):  # 0.0001 stands in for "no discounting"
    rh = rt / M["operating_hours_per_a"]
    f = lambda T: m.disc_age_eac(T, eta, kk, 1.0, cf, rh)
    Tst = m.golden(f, 500.0, 9000.0)
    rows.append([rt, Tst, f(Tst) * 1000.0, f(T0) * 1000.0, (f(T0) - f(Tst)) / f(Tst)])
r.line("discounted age replacement; rate per operating hour = r / 6000")
r.table(["rate", "T* h", "EAC/1000h", "EAC at T0", "loss at T0"], rows, ["", ".1f", ".5f", ".5f", ".2e"])
r.line()
cp = M["c_preventive_Mcu"]
hrs = M["operating_hours_per_a"]
npump = M["pumps"]
cost_age = c.M66.age_cost_rate(T0, eta, kk, cf)
cost_rtf = c.M66.run_to_failure_rate(eta, kk, cf)
r.kv("age policy, cost per 1000 h (units of c_p)", cost_age * 1000.0, ".4f")
r.kv("run to failure, cost per 1000 h", cost_rtf * 1000.0, ".4f")
r.kv("saving against run to failure", 1.0 - cost_age / cost_rtf, ".4f", "(base: run to failure)")
r.kv("Chapter 66 key policy.saving_against_run_to_failure", c.H66["policy.saving_against_run_to_failure"]["value"], ".4f")
yr_age = cost_age * hrs * npump * cp
yr_rtf = cost_rtf * hrs * npump * cp
r.kv("annual cost, age policy (4 pumps)", yr_age, ".4f", "Mcu/a")
r.kv("annual cost, run to failure", yr_rtf, ".4f", "Mcu/a")
r.kv("annual saving", yr_rtf - yr_age, ".4f", "Mcu/a")
rows = []
for rt in R3:
    a = m.annuity(rt, M["life_a"])
    rows.append([rt, a, yr_age * a, yr_rtf * a, (yr_rtf - yr_age) * a])
r.line()
r.table(["rate", "a(40)", "PV age", "PV run-to-fail", "PV saving"], rows, ["", ".4f", ".3f", ".3f", ".3f"])
r.line()
r.line("Shared spares pool: Chapter 62's 12 units, target 0.95")
sp = c.data.reg("procure62.spares")
S_pool = int(c.H62["spares.count_for_target"]["value"])
S_sep = int(c.H66["spares.split_stock_for_target"]["value"])
price = M["spare_price_Mcu"]
fail_per_a = sp["n_units"] * sp["lam_per_year"]
rows = []
for rt in R3:
    hold = rt + M["holding_extra"]
    cs, cp_ = S_sep * price * hold, S_pool * price * hold
    tr = fail_per_a * M["transfer_cost_Mcu"]
    rows.append([rt, hold, cs, cp_, tr, cs - cp_ - tr, (cs - cp_ - tr) * m.annuity(rt, M["life_a"])])
r.line(f"separate {S_sep} (Ch 66), pooled {S_pool} (Ch 62), price {price} Mcu")
r.table(["rate", "hold rate", "separate", "pooled", "transfers", "net saving", "PV 40 a"], rows, ["", ".2f", ".4f", ".4f", ".4f", ".4f", ".3f"])
r.line()
r.kv("failures per a over the 12 units", fail_per_a, ".3f")
sav = (S_sep - S_pool) * price * (0.08 + M["holding_extra"])
r.kv("holding saving at 0.08", sav, ".4f", "Mcu/a")
r.kv("break-even cost of one transfer at 0.08", sav / fail_per_a, ".4f", "Mcu")
r.kv("   as a multiple of the assumed transfer cost", sav / fail_per_a / M["transfer_cost_Mcu"], ".2f")
if MAIN:
    r.save(c.out("l_maint"))
    c.publish(maint_Tstar_008=rows and m.golden(lambda T: m.disc_age_eac(T, eta, kk, 1.0, cf, 0.08 / hrs), 500.0, 9000.0), maint_yr_age=yr_age,
              maint_yr_rtf=yr_rtf, maint_pv_saving_005=(yr_rtf - yr_age) * m.annuity(0.05, 40), maint_pv_saving_008=(yr_rtf - yr_age) * m.annuity(0.08, 40),
              maint_pool_saving_008=rows[2][5], maint_pool_breakeven_transfer=sav / fail_per_a)
