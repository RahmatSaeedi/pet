r"""Lesson g-fund: the engineering basis of the liability and the arithmetic of a sinking fund.  Chapter 69 owns
the cost machinery; this lesson owns what the liability IS (A-1347 relative units) and how a fund behaves."""
import math

import common as c
import model as m
import plan

F = c.A("funding")
T = c.LIFE_A
RATES = [F["rates"]["chapter24_35"], F["rates"]["chapter43"], F["rates"]["chapter5"]]
SIG = F["sigma_ln_cost"]
W0 = plan.strategy_cost(0.0)["work"]

if __name__ == "__main__":
    r = c.Report()
    r.line("Lesson g-fund: sinking fund over the operating life")
    r.kv("payment horizon (Ch 24 life)", T, ".0f", "a")
    r.kv("liability L, immediate work (A-1347 units)", W0, ".0f")
    r.kv("sigma ln cost (A-1348)", SIG, ".2f")
    r.line()
    rows = []
    for rt in RATES:
        p = m.sinking_payment(1.0, rt, T)
        rows.append([rt, p, p * T, m.pv_factor(rt, T), m.fund_balance(p, rt, T)])
    r.table(["rate", "pay/L per a", "pay x T", "PV of L", "check balance"], rows,
            [".2f", ".5f", ".4f", ".4f", ".6f"])
    r.line("rates: 0.05 Ch 24 (also Ch 35, not read here), 0.07 Ch 43, 0.08 Ch 5")
    r.line("base for this chapter = 0.05, because the horizon is Chapter 24's 40 a")
    r.line()
    p5 = m.sinking_payment(1.0, RATES[0], T)
    rows = []
    for real in (0.0, 0.02, 0.03, 0.05, 0.07):
        bal = m.fund_balance(p5, real, T)
        rows.append([real, bal, 1.0 - bal])
    r.table(["realised rate", "balance/L", "shortfall/L"], rows, [".2f", ".4f", ".4f"])
    r.line()
    rows = []
    for tc in (10, 20, 30, 40):
        bal = m.fund_balance(p5, RATES[0], tc)
        rows.append([tc, bal, 1.0 - bal])
    r.table(["shutdown at a", "balance/L", "unfunded/L"], rows, [".0f", ".4f", ".4f"])
    r.line()
    rows = []
    for z, lab in ((0.0, "median"), (1.2816, "P90"), (1.645, "P95")):
        rows.append([lab, m.lognormal_quantile_factor(SIG, z), m.sinking_payment(m.lognormal_quantile_factor(SIG, z), RATES[0], T)])
    r.table(["funded to", "factor on L", "payment per a"], rows, ["s", ".4f", ".5f"])
    r.kv("lognormal mean / median", m.lognormal_mean_factor(SIG), ".4f")
    r.kv("probability cost exceeds a fund set at the median", 0.5, ".2f")
    r.line()
    # net rate when the liability itself escalates (rate net of escalation); Chapter 69 owns escalation
    rows = []
    for e in (0.0, 0.01, 0.02, 0.03):
        net = (1.0 + RATES[0]) / (1.0 + e) - 1.0
        rows.append([e, net, m.sinking_payment(1.0, net, T)])
    r.table(["escalation", "net rate", "pay/L per a"], rows, [".2f", ".4f", ".5f"])
    r.line()
    # governance: a review that notices a shortfall early and resets the payment for the years left
    real_first = 0.03
    rows = []
    for yr in (10, 20, 30):
        bal = m.fund_balance(p5, real_first, yr)
        need = 1.0 - bal * (1.0 + RATES[0]) ** (T - yr)
        new_pay = need * RATES[0] / ((1.0 + RATES[0]) ** (T - yr) - 1.0)
        rows.append([yr, bal, new_pay, new_pay / p5 - 1.0])
    r.table(["review at a", "balance/L", "new pay/L per a", "raise vs plan"], rows, [".0f", ".4f", ".5f", ".3f"])
    r.line(f"first years earn {real_first:.2f}; later years assumed to earn {RATES[0]:.2f} again")
    r.line()
    # the same planned rate, a lower real rate: a plan that waits leans longer on interest
    import l_twowalls as z
    r.line("planned at 0.05; earned rate lower; money there / money needed")
    rows = []
    for real in (0.05, 0.04, 0.03, 0.02):
        got = m.fund_balance(p5, real, T)
        rows.append([real, got] + [got * z.bill(w, z.S, z.R, z.T) / z.bill(w, z.S, real, z.T) for w in (z.W_CLASS, z.W_SMOOTH)])
    r.table(["earned", "at once", "wait 30 a, classes", "wait 30 a, smooth"], rows, [".2f", ".4f", ".4f", ".4f"])
    c.save(r, "l_fund")
