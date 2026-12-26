r"""Lessons d-vdata and d-longlead: which vendor document threatens the schedule, and when is it
worth ordering before the design is frozen (A-1226, A-1221).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch62/l_vdata.py"""
import math

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"


def criticality_rows():
    """One row per vendor document: float, z, P(late), expected days late, expected cost, rank."""
    rows = []
    for name, promised, needed, sd, cost in c.VD["docs"]:
        flt = needed - promised
        z = flt / sd
        pl = m.p_late(promised, needed, sd)
        el = m.expected_lateness(promised, needed, sd)
        rows.append(dict(name=name, promised=promised, needed=needed, sd=sd, cost=cost, flt=flt,
                         z=z, p_late=pl, e_late=el, e_cost=el * cost))
    return rows


# ---------------------------------------------------------------------- d-vdata
r = Report()
r.line("Vendor-data criticality schedule (A-1226)")
# [start: crit]
def loss(z):
    """E[max(0, Z - z)] for a standard normal Z."""
    return m.phi(z) - z * (1.0 - m.Phi(z))
# [end: crit]
rows = criticality_rows()
for x in rows:
    assert abs(x["e_late"] - x["sd"] * loss(x["z"])) < 1e-9
r.table(["document", "prom", "need", "float", "sd", "z", "P(late)", "E[d]", "cu/d", "E[cu]"],
        [[x["name"], x["promised"], x["needed"], x["flt"], x["sd"], x["z"], x["p_late"], x["e_late"],
          x["cost"], x["e_cost"]] for x in rows],
        ["", ".0f", ".0f", ".0f", ".0f", ".2f", ".4f", ".3f", ".2f", ".4f"])
r.line("  prom, need: promised and needed day; E[d]: expected days late;")
r.line("  E[cu]: expected cost")
r.line()
byfloat = sorted(rows, key=lambda x: x["flt"])
byplate = sorted(rows, key=lambda x: -x["p_late"])
bycost = sorted(rows, key=lambda x: -x["e_cost"])
r.line("by float, smallest first: " + " ".join(x["name"] for x in byfloat[:4]))
r.line("by P(late), largest first: " + " ".join(x["name"] for x in byplate[:4]))
r.line("by expected cost:        " + " ".join(x["name"] for x in bycost[:4]))
r.line()
r.kv("sum of expected costs", sum(x["e_cost"] for x in rows), ".4f", "cu")
r.kv("share of the top three", sum(x["e_cost"] for x in bycost[:3]) / sum(x["e_cost"] for x in rows), ".4f")
r.kv("documents with P(late) above 0.5", sum(1 for x in rows if x["p_late"] > 0.5))
r.kv("documents with float below 10 d", sum(1 for x in rows if x["flt"] < 10))
r.line()
r.line("Loss function of the standard normal, L(z) = phi(z) - z (1 - Phi(z))")
r.table(["z", "phi(z)", "1-Phi(z)", "L(z)"],
        [[z, m.phi(z), 1 - m.Phi(z), loss(z)] for z in (-2.0, -1.0, 0.0, 1.0, 2.0, 3.0)],
        [".1f", ".5f", ".5f", ".5f"])
if MAIN:
    r.save(c.out("l_vdata"))
    c.publish(vd_top_cost=bycost[0]["e_cost"], vd_sum_cost=sum(x["e_cost"] for x in rows))

# ---------------------------------------------------------------------- d-longlead
r = Report()
LL = c.LL
need, frz, carry = LL["need_day"], LL["freeze_day"], LL["carry_rate_per_year"]
cday = c.CH["delay_cost_cu_per_day"]
r.line("Order before the design freeze? (A-1221, A-1220)")
r.kv("need on site (day)", need, ".0f")
r.kv("design freeze (day)", frz, ".0f", "(order here, or at day 0)")
r.kv("cost of a project day", cday, ".2f", "cu")
r.kv("carrying rate", carry, ".2f", "per year")
r.line()
# [start: early]
rows = []
for name, price, q, R, lead in LL["items"]:
    flt = need - lead                         # float if ordered at day 0
    saved = m.early_gain_days(frz, flt)       # days late if ordered later
    gain = saved * cday                       # worth of those days, in cu
    cost = q * R + price * carry * frz / 365.0
    rows.append([name, lead, flt, saved, gain, q * R, cost - q * R, cost,
                 "early" if gain > cost else "wait"])
# [end: early]
r.table(["item", "lead", "float", "saved", "gain", "q R", "carry", "cost", "decision"], rows, ["", ".0f", ".0f", ".0f", ".3f", ".3f", ".3f", ".3f", ""])
r.line()
r.line("Break-even probability of a design change: q* = (gain - carry) / R")
rows = []
for name, price, q, R, lead in LL["items"]:
    flt = need - lead
    gain = m.early_gain_days(frz, flt) * cday
    carry_cost = price * carry * frz / 365.0
    qs = (gain - carry_cost) / R
    rows.append([name, q, qs, qs / q if q else 0.0])
r.table(["item", "q assumed", "q*", "q*/q"], rows, ["", ".3f", ".4f", ".2f"])
r.line()
r.line("The same decision against the cost of a project day (item B)")
name, price, q, R, lead = LL["items"][1]
flt = need - lead
rows = []
for cd in (0.02, 0.05, 0.08, 0.12, 0.20):
    gain = m.early_gain_days(frz, flt) * cd
    cost = q * R + price * carry * frz / 365.0
    rows.append([cd, gain, cost, "early" if gain > cost else "wait"])
r.table(["cu per day", "gain cu", "cost cu", "decision"], rows, [".2f", ".3f", ".3f", ""])
if MAIN:
    r.save(c.out("l_longlead"))
