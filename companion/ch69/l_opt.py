r"""Lessons o-tree and o-lattice: a staged investment as a decision tree with the value of perfect information
and of flexibility, and the option to wait as a binomial lattice against the Black-Scholes closed form
(A-1373, A-1374).  Every input is a teaching value (U-683, U-684).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch69/l_opt.py"""
import math

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
S = c.STG
RATE = c.RT["high"]                       # 0.08, the Chapter 5 rate: the investment lessons price at Chapter 5's rate
V_DOSE = S["value_per_dose_cu"] / 1e6     # Mcu per dose
LIFE, DS = S["life_a"], S["decide_year"]
SMALL, LARGE = S["small"], S["large"]
SC = S["scenarios"]


def pvs(flow, t0, t1):
    """PV at time 0 of a flow per year paid at the end of years t0+1 ... t1."""
    return sum(flow / (1.0 + RATE) ** t for t in range(t0 + 1, t1 + 1))


def plan_values(Q):
    """Present value of each plan in a scenario with Q doses per a (all in Mcu, at t = 0)."""
    flow = lambda K, fixed: V_DOSE * min(Q, K) - fixed
    large = -LARGE["capex_Mcu"] + pvs(flow(LARGE["K"], LARGE["fixed_Mcu"]), 0, LIFE)
    small = -SMALL["capex_Mcu"] + pvs(flow(SMALL["K"], SMALL["fixed_Mcu"]), 0, LIFE)
    early = -SMALL["capex_Mcu"] + pvs(flow(SMALL["K"], SMALL["fixed_Mcu"]), 0, DS)
    keep = pvs(flow(SMALL["K"], SMALL["fixed_Mcu"]), DS, LIFE)
    expand = -S["expand_cost_Mcu"] / (1.0 + RATE) ** DS + pvs(flow(LARGE["K"], LARGE["fixed_Mcu"]), DS, LIFE)
    large_cont = pvs(flow(LARGE["K"], LARGE["fixed_Mcu"]), DS, LIFE)
    return dict(large=large, small=small, early=early, keep=keep, expand=expand, large_cont=large_cont,
                large_ab=-LARGE["capex_Mcu"] + pvs(flow(LARGE["K"], LARGE["fixed_Mcu"]), 0, DS) + max(large_cont, 0.0))


# ------------------------------------------------------------------ o-tree
r = Report()
r.line("A staged investment as a decision tree (A-1373; all inputs teaching values)")
r.kv("rate (Chapter 5's)", RATE, ".2f")
r.kv("value of one dose (Chapter 43 margin per exam)", S["value_per_dose_cu"], ".0f", "cu")
r.kv("decision year", DS, "d")
r.line()
rows, V = [], {}
for nm, (p, Q) in SC.items():
    v = plan_values(Q)
    # [start: tree]
    best = max(v["keep"], v["expand"], 0.0)
    v["staged"] = v["early"] + best
    # [end: tree]
    V[nm] = v
    rows.append([nm, p, Q, v["large"], v["small"], v["keep"], v["expand"], v["staged"]])
r.table(["scenario", "p", "doses/a", "large", "small", "keep at 3", "expand at 3", "staged"], rows,
        ["", ".2f", ".0f", ".2f", ".2f", ".2f", ".2f", ".2f"])
r.line()
ev = {k: sum(SC[s][0] * V[s][k] for s in SC) for k in ("large", "small", "staged", "large_ab")}
r.line("Expected present value of each plan (Mcu)")
rows = [[k, ev[k]] for k in ev]
r.table(["plan", "EV"], rows, ["", ".3f"])
r.line()
evpi_val = sum(SC[s][0] * max(V[s]["large"], V[s]["small"], V[s]["staged"], 0.0) for s in SC)
best_now = max(ev["large"], ev["small"], ev["staged"], 0.0)
r.kv("best plan now", max(("large", "small", "staged"), key=lambda k: ev[k]))
r.kv("EV of the best plan now", best_now, ".3f", "Mcu")
r.kv("EV with perfect information (best plan per scenario)", evpi_val, ".3f", "Mcu")
r.kv("value of perfect information", evpi_val - best_now, ".3f", "Mcu")
r.kv("value of flexibility: staged over best of large, small", ev["staged"] - max(ev["large"], ev["small"]), ".3f", "Mcu")
r.kv("value of the abandonment option on the large plan", ev["large_ab"] - ev["large"], ".3f", "Mcu")
r.kv("probabilities sum to", sum(p for p, _ in SC.values()), ".2f")
r.line()
r.line("Where the ranking flips: probability moved from base to high scenario")
rows = []
for dp in (-0.2, -0.1, 0.0, 0.1, 0.2, 0.3):
    pl = {"low": SC["low"][0], "base": SC["base"][0] - dp, "high": SC["high"][0] + dp}
    if min(pl.values()) < 0:
        continue
    row = [dp, pl["high"]]
    for k in ("large", "small", "staged"):
        row.append(sum(pl[s] * V[s][k] for s in SC))
    rows.append(row)
r.table(["shift", "p high", "large", "small", "staged"], rows, [".1f", ".2f", ".3f", ".3f", ".3f"])
r.line()
r.line("Staged against large: break-even weight on the low scenario")
for plo in (0.1, 0.2, 0.3, 0.4, 0.5):
    rest = 1.0 - plo
    pb = rest * SC["base"][0] / (SC["base"][0] + SC["high"][0])
    ph = rest - pb
    pl = {"low": plo, "base": pb, "high": ph}
    d = sum(pl[s] * (V[s]["staged"] - V[s]["large"]) for s in SC)
    r.kv(f"  p(low) = {plo:.1f}: staged minus large", d, ".3f", "Mcu")
if MAIN:
    r.save(c.out("l_tree"))
    c.publish(tree_ev_large=ev["large"], tree_ev_small=ev["small"], tree_ev_staged=ev["staged"], tree_evpi=evpi_val - best_now,
              tree_flex=ev["staged"] - max(ev["large"], ev["small"]), tree_ev_perfect=evpi_val, tree_aband=ev["large_ab"] - ev["large"])

# ------------------------------------------------------------------ o-lattice
r = Report()
r.line("The option to wait as a binomial lattice (A-1374; teaching inputs)")
La = c.LAT
a_f = m.annuity(RATE, LIFE)
delta = 1.0 / a_f
rf = c.RT["risk_free"]
r.kv("project value now V0", La["V0_Mcu"], ".1f", "Mcu")
r.kv("investment cost K", La["strike_Mcu"], ".1f", "Mcu")
r.kv("static NPV V0 - K", La["V0_Mcu"] - La["strike_Mcu"], ".2f", "Mcu")
r.kv("volatility sigma", La["sigma"], ".2f", "1/sqrt(a)")
r.kv("horizon T", La["T_a"], ".1f", "a")
r.kv("risk-free rate", rf, ".3f")
r.kv("cash-flow yield delta = 1/annuity(0.08, 20)", delta, ".5f", "1/a")
r.line()
bs = m.bs_call(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], La["sigma"], rf, delta)
rows = []
for n in La["steps_grid"]:
    am, now, p = m.crr(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], La["sigma"], rf, delta, n, True)
    eu = m.crr(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], La["sigma"], rf, delta, n, False)[0]
    rows.append([n, p, am, eu, eu - bs])
r.table(["steps", "p up", "American", "European", "Euro - BS"], rows, [".0f", ".4f", ".5f", ".5f", ".2e"])
r.line()
r.kv("Black-Scholes European value (closed form)", bs, ".5f", "Mcu")
big = 800
am800 = m.crr(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], La["sigma"], rf, delta, big, True)[0]
eu800 = m.crr(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], La["sigma"], rf, delta, big, False)[0]
r.kv("lattice European, 800 steps", eu800, ".5f", "Mcu")
r.kv("lattice American, 800 steps", am800, ".5f", "Mcu")
r.kv("early-exercise premium (American minus European)", am800 - eu800, ".5f", "Mcu")
r.kv("value of waiting (American minus static NPV)", am800 - (La["V0_Mcu"] - La["strike_Mcu"]), ".4f", "Mcu")
r.kv("   as a share of the static NPV", (am800 - (La["V0_Mcu"] - La["strike_Mcu"])) / (La["V0_Mcu"] - La["strike_Mcu"]), ".3f")
r.line()
r.line("Why the lattice rate must be the RISK-FREE one, measured: put each of")
r.line("the book's three PROJECT rates in the lattice instead of 0.03 and see")
r.line("what it does to p, to the option and to the no-arbitrage bounds.")
# [start: whichrate]
rows = []
for rr in (rf, c.RT["low"], c.RT["mid"], c.RT["high"]):
    am_, _, p_ = m.crr(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], La["sigma"], rr, delta, 400, True)
    eu_ = m.crr(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], La["sigma"], rr, delta, 400, False)[0]
    # the European call can never be worth less than V0 e^{-delta T} - K e^{-r T}, nor more than V0 e^{-delta T}
    raw_ = La["V0_Mcu"] * math.exp(-delta * La["T_a"]) - La["strike_Mcu"] * math.exp(-rr * La["T_a"])
    lo_ = max(raw_, 0.0)
    rows.append([rr, p_, am_, eu_, raw_, lo_, (eu_ - lo_) / eu_])
# [end: whichrate]
r.table(["lattice r", "p up", "American", "European", "raw bound", "bound used", "slack/euro"],
        rows, [".3f", ".4f", ".4f", ".4f", "+.4f", ".4f", ".3f"])
r.line("READ THE 'raw bound' COLUMN BEFORE BELIEVING THE BOUND: it is NEGATIVE at")
r.line("0.03 and 0.05, so the binding constraint there is only 'value >= 0' and")
r.line("the test is VACUOUS -- slack is 100 % of the option value.  Only the two")
r.line("higher rates give a bound with any content (slack 97 % and 84 %), and")
r.line("even those are weak.  So the table shows the lattice is self-consistent")
r.line("at every r; it does NOT show that any r is defensible.")
r.kv("option value at the Chapter 5 rate over the value at 0.03",
     rows[3][2] / rows[0][2], ".4f")
r.kv("   so the choice of lattice rate moves the answer by",
     100.0 * (rows[3][2] / rows[0][2] - 1.0), ".2f", "%")
r.line("Every row obeys the bound, so no row is arbitrage on its own terms:")
r.line("the lattice is internally consistent at ANY r.  What picks 0.03 is the")
r.line("replicating portfolio -- the bond leg is BORROWED, at the borrowing")
r.line("rate, and a project rate is a required RETURN, not a borrowing cost.")
r.kv("delta over the lattice rate, at r = 0.03", delta / rf, ".3f")
r.kv("   the same ratio at the Chapter 5 rate", delta / c.RT["high"], ".3f")
r.line("delta > r is what makes waiting costly; at 0.08 the margin nearly closes")
r.line("and the early-exercise premium below shows it.")
r.line()
r.line("Volatility is the price of waiting (steps 400)")
rows = []
for sg in La["sigma_grid"]:
    am_ = m.crr(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], sg, rf, delta, 400, True)[0]
    eu_ = m.crr(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], sg, rf, delta, 400, False)[0]
    rows.append([sg, am_, eu_, m.bs_call(La["V0_Mcu"], La["strike_Mcu"], La["T_a"], sg, rf, delta), am_ - (La["V0_Mcu"] - La["strike_Mcu"])])
r.table(["sigma", "American", "European", "Black-Scholes", "waiting value"], rows, [".2f", ".4f", ".4f", ".4f", ".4f"])
r.line()
r.line("Project value V0: where it stops paying to wait (American, 400 steps)")
rows = []
for V0 in (10.0, 12.0, 14.0, 15.5, 17.0, 20.0, 24.0, 30.0):
    am_ = m.crr(V0, La["strike_Mcu"], La["T_a"], La["sigma"], rf, delta, 400, True)[0]
    rows.append([V0, V0 - La["strike_Mcu"], am_, am_ - max(V0 - La["strike_Mcu"], 0.0), "invest now" if am_ <= V0 - La["strike_Mcu"] + 1e-9 else "wait"])
r.table(["V0", "static NPV", "option", "waiting value", "decision"], rows, [".1f", ".2f", ".4f", ".4f", ""])
lo, hi = La["strike_Mcu"], 200.0
for _ in range(60):
    mid = 0.5 * (lo + hi)
    am_ = m.crr(mid, La["strike_Mcu"], La["T_a"], La["sigma"], rf, delta, 200, True)[0]
    if am_ > mid - La["strike_Mcu"] + 1e-9:
        lo = mid
    else:
        hi = mid
r.kv("threshold V0 above which to invest now (200 steps)", 0.5 * (lo + hi), ".2f", "Mcu")
r.kv("   threshold over the cost K", 0.5 * (lo + hi) / La["strike_Mcu"], ".3f")
if MAIN:
    r.save(c.out("l_lattice"))
    c.publish(lat_bs=bs, lat_eu800=eu800, lat_am800=am800, lat_premium=am800 - eu800, lat_wait_value=am800 - (La["V0_Mcu"] - La["strike_Mcu"]),
              lat_delta=delta, lat_threshold=0.5 * (lo + hi))
