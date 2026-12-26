"""Lesson sec-ch35-g-programme: lognormal annual dose of a monitored group,
exceedance probabilities. Writes diagrams/data/ch35-lognormal.csv.
Output: expected/l_g_programme.txt"""
import math
import common as c
from common import Report, m, data
from homayoun.report import write_csv


# [start: solve]
def exceed_table(par, cons):
    med, gsd, n = par["median_mSv_per_a"], par["gsd"], par["monitored_persons"]
    inv = par["investigation_fraction_of_constraint"] * cons
    out = []
    for x in (inv, cons, 2 * cons, data.reg("icrp103.limits_planned")
              ["occupational_effective_mSv_per_a_avg5"]):
        p = m.lognormal_exceed(med, gsd, x)
        out.append([x, p, n * p, m.any_exceeds(p, n)])
    return out
# [end: solve]


def main():
    par = data.reg("ch35.monitoring")
    cons = data.reg("ch35.constraint_budget")["worker_constraint_mSv_per_a"]
    r = Report()
    r.kv("median (mSv/a)", par["median_mSv_per_a"], ".2f")
    r.kv("geometric sd", par["gsd"], ".2f")
    r.kv("mean = median exp(s2/2) (mSv/a)",
         m.lognormal_mean(par["median_mSv_per_a"], par["gsd"]), ".3f")
    r.kv("mean / median", m.lognormal_mean(par["median_mSv_per_a"], par["gsd"])
         / par["median_mSv_per_a"], ".3f")
    r.kv("persons monitored", par["monitored_persons"], ".0f")
    r.line()
    tab = exceed_table(par, cons)
    r.table(["level (mSv)", "P(one)", "expected n", "P(any of n)"], tab,
            [".2f", ".4f", ".3f", ".4f"])
    r.line()
    n = par["monitored_persons"]
    r.kv("collective dose n x mean (person-mSv)",
         n * m.lognormal_mean(par["median_mSv_per_a"], par["gsd"]), ".2f")
    # share of collective dose from persons above the constraint (exact)
    s = math.log(par["gsd"])
    z = (math.log(cons) - math.log(par["median_mSv_per_a"])) / s
    share = 1.0 - m.norm_cdf(z - s)
    r.kv("share of collective dose above the constraint", share, ".4f")
    r.line()
    r.line("somebody above the constraint in two years running (independent years)")
    r.kv("a person named beforehand", tab[1][1] ** 2, ".4f")
    r.kv("the person singled out by the first year, next year", tab[1][1], ".4f")
    r.kv("at least one of the group in both years", m.any_exceeds(tab[1][1] ** 2, n), ".3f")
    pts = []
    for i in range(1, 121):
        x = i * 0.05
        pdf = math.exp(-0.5 * ((math.log(x) - math.log(par["median_mSv_per_a"])) / s) ** 2) \
            / (x * s * math.sqrt(2 * math.pi))
        pts.append([x, pdf])
    write_csv("diagrams/data/ch35-lognormal.csv", ["dose_mSv", "pdf"], pts)
    r.save("companion/ch35/expected/l_g_programme.txt")


if __name__ == "__main__":
    main()
