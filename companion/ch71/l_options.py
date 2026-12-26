r"""Lessons c-define and c-screen: the three options as Chapter 5 defines them, what each installs, the annual cost
of each over its own life, the must-have screen, and Pareto dominance on the criteria the book measures.
A dominance that appears when the reactor's cost is left out of the criteria disappears the moment any share of
it is charged to PET.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch71/l_options.py"""
import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN

doses, lcod, reactor_annual, therapy_doses, breakeven = c.W5.solve()
life, capex, fixed, var = c.COSTS["lifetime_a"], c.COSTS["capex_M"], c.COSTS["fixed_opex_M"], c.COSTS["variable_per_dose"]
r8 = c.RATE5

r = Report()
r.line("The three options as Chapter 5 defines them (register mcda.options, A-084)")
for n, o in zip(c.NAMES, c.OPTIONS):
    r.line(f"  {n}: {o}")
r.line()
inst = {"A": ("none", "none"), "B": ("yes", "none"), "C": ("yes", "yes")}
rows = []
for n in c.NAMES:
    rows.append([n, inst[n][0], inst[n][1], capex[n], fixed[n], var[n], life[n]])
r.table(["option", "cyclotron", "reactor", "capex M", "fixed M/a", "var/dose", "life a"], rows,
        ["", "", "", ".1f", ".1f", ".0f", "d"])
r.line("Chapter 5 column C is the reactor INCREMENT over B (own capex, fixed)")
r.line()
# annual cost of each OPTION over its own life, at Chapter 5's rate and the catchment volume
# [start: annual]
def annual_cost(n, d=doses, rate=r8):
    base = capex[n] * 1e6 * m.crf(rate, life[n]) + fixed[n] * 1e6 + var[n] * d
    return base
ann = {"A": annual_cost("A"), "B": annual_cost("B")}
# campus = B + the reactor increment
ann["C"] = (ann["B"] + capex["C"] * 1e6 * m.crf(r8, life["C"])
            + fixed["C"] * 1e6)
# [end: annual]
r.kv("FDG doses per year (catchment)", doses, ".1f")
r.kv("rate (Chapter 5's)", r8, ".2f")
r.table(["option", "annual cost M/a", "per FDG dose"], [[n, ann[n] / 1e6, lcod[n]] for n in c.NAMES], ["", ".3f", ".1f"])
r.kv("reactor increment annual cost", reactor_annual / 1e6, ".3f", "M/a")
r.kv("C annual cost over B annual cost", ann["C"] / ann["B"], ".2f")
r.kv("C per FDG dose at the PET share of Chapter 5", lcod["C"], ".1f")
r.kv("that PET share", c.PET_SHARE5, ".2f")
r.line()
# screen
fmax, rad, ok = c.W3.screening()
r.line("Must-have screen (A-084): every listed product can be delivered")
r.kv("largest total decay-factor cap used", fmax, ".0f")
r.kv("purchased C-11 road radius at that cap", rad, ".0f", "km")
r.table(["option", "passes the screen"], [[n, "yes" if o else "no"] for n, o in zip(c.NAMES, ok)], ["", ""])
r.line()
# dominance on measured criteria
_, lost, cost, _ = c.W3.score_matrix()
routes = c.R7.ROUTES
own = {"A": 0, "B": m.own_count(routes, ["cyclotron"])[0], "C": m.own_count(routes, ["cyclotron", "reactor"])[0]}
listed = m.own_count(routes, ["cyclotron"])[1]
# [start: dominance]
# patients lost (lower), cost per dose (lower), products made (higher)
sense3 = [-1, -1, +1]
rows3 = [[lost[i], cost[i], own[n]] for i, n in enumerate(c.NAMES)]
# add the option's whole annual cost
sense4 = sense3 + [-1]
rows4 = [row + [ann[n] / 1e6] for row, n in zip(rows3, c.NAMES)]
D3, D4 = m.dominance_matrix(rows3, sense3), m.dominance_matrix(rows4, sense4)
# [end: dominance]
r.line("Pareto dominance, row dominates column (1 = yes)")
r.line("3 criteria: patients lost, cost per FDG dose, products made")
r.table(["", "A", "B", "C"], [[n] + D3[i] for i, n in enumerate(c.NAMES)], ["", "d", "d", "d"])
r.line("same, with the whole annual cost added (4 criteria)")
r.table(["", "A", "B", "C"], [[n] + D4[i] for i, n in enumerate(c.NAMES)], ["", "d", "d", "d"])
r.line("values compared")
r.table(["option", "lost pat/a", "cost/dose", "products", "annual M"], [[n] + rows4[i][:3] + [rows4[i][3]] for i, n in enumerate(c.NAMES)],
        ["", ".2f", ".1f", "d", ".3f"])
r.kv("products on the provisional list", listed, "d")
r.line()
# how little share removes the dominance of C over B
unit = reactor_annual / doses
r.kv("cu per FDG dose added by a PET share s = 1", unit, ".1f")
r.kv("cu per FDG dose added by s = 0.01", 0.01 * unit, ".1f")
smin_any = 1e-9
rowsC = [lost[2], cost[2] + smin_any * unit, own["C"]]
r.kv("C dominates B on 3 criteria when s = 0", m.pareto_dominates(rows3[2], rows3[1], sense3))
r.kv("same for s of one in a billion", m.pareto_dominates(rowsC, rows3[1], sense3))
if MAIN:
    r.save(c.out("l_options"))
    c.publish(opt_annual_A=ann["A"], opt_annual_B=ann["B"], opt_annual_C=ann["C"], opt_reactor_unit_per_dose=unit,
              opt_own_A=own["A"], opt_own_B=own["B"], opt_own_C=own["C"], opt_listed=listed,
              opt_dom3_C_over_B=float(D3[2][1]), opt_dom4_any=float(sum(map(sum, D4))))
