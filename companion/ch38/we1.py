"""WE 38-1 (E): two-train unavailability with common cause, small tree, and
Chapter 5's two-supplier days lost as the same arithmetic."""
import common as c
import model as m
from homayoun import data
from homayoun.report import Report

r = Report()
p = c.small_p()
mcs = m.mocus(c.SMALL_TREE, "TOP")


# [start: solve]
def solve(beta):
    pp = c.small_p(beta)
    cuts = m.mocus(c.SMALL_TREE, "TOP")
    return m.rare_event(cuts, pp), m.exact_mcs(cuts, pp)
# [end: solve]


r.line("part A: two pump-and-valve trains with a shared supply")
r.table(["cut set", "P(cut)"],
        [[" . ".join(sorted(s)), m.p_cut(s, p)] for s in mcs], ["s", ".4e"])
re, ex = solve(c.BETA)
r.kv("rare-event sum", re, ".4e")
r.kv("exact", ex, ".4e")
r.kv("rare-event relative error", re / ex - 1, ".2e")
re0, ex0 = solve(0.0)
r.kv("beta = 0, exact", ex0, ".4e")
r.kv("ratio exact(beta=0.10) / exact(beta=0)", ex / ex0, ".2f")
r.kv("share of the sum carried by CCF + ELEC", (p["CCF"] + p["ELEC"]) / re, ".4f")
r.line()
r.line("part B: Chapter 5's suppliers (u = 0.05 per day) with the same tree")
a = data.reg("reliability.daily_availability")["regional_supplier"]
u = 1 - a
beta = c.BETA
tree = {"TOP": ("OR", ["CCF", "BOTH"]), "BOTH": ("AND", ["A", "B"])}
pp = {"A": (1 - beta) * u, "B": (1 - beta) * u, "CCF": beta * u}
mc = m.mocus(tree, "TOP")
r.kv("independent parts, per day", ((1 - beta) * u) ** 2, ".4e")
r.kv("common part, per day", beta * u, ".4e")
r.kv("rare-event days lost per 250 d", m.rare_event(mc, pp) * 250, ".4f")
r.kv("exact days lost per 250 d", m.exact_mcs(mc, pp) * 250, ".4f")
r.kv("Chapter 5 days lost (we2_reliability)", (1 - c.m5.identical_with_ccf(a, 2, beta)) * 250, ".4f")
r.kv("no-redundancy days lost (one supplier)", u * 250, ".2f")
c.publish(we1_rare=m.rare_event(mc, pp) * 250, we1_exact=m.exact_mcs(mc, pp) * 250,
          we1_ch5=(1 - c.m5.identical_with_ccf(a, 2, beta)) * 250)
r.line()
sep = p["CCF"] + (p["PA"] + p["VA"]) ** 2
r.kv("two separate supplies, no common cause", sep + p["ELEC"] ** 2, ".3e")
r.kv("two like supplies with beta = 0.1", sep + ((1 - beta) * p["ELEC"]) ** 2 + beta * p["ELEC"], ".3e")
r.save(c.out("we1"))
