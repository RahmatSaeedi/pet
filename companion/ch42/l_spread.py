"""Lesson e-extrap: what thirty numbers can say about the 10,000-year level.

Two experiments, 4000 records of thirty years each: (1) from the Gumbel law fitted to the record
(what the engineers can do themselves); (2) from the law that made the river (what only we can do).
Every record is read by both engineers: a line on probability paper (i/(n+1)) and maximum likelihood."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m
from homayoun.report import write_csv

Report = c.Report
B = 4000
Y = m.y_of_T(1e4)


# [start: read]
def both(v):
    """10,000-year level of one record: (line on paper, maximum likelihood)."""
    a1, b1 = m.gumbel_fit_pp(v, "weibull")
    a2, b2 = m.gumbel_fit_mle(v)
    return a1 + b1 * Y, a2 + b2 * Y
# [end: read]


def gringorten(rec):
    """10,000-year level by the same line with another plotting rule, (i - 0.44)/(n + 0.12)."""
    out = []
    for v in rec:
        ag, bg = m.gumbel_fit_pp(v, "gringorten")
        out.append(ag + bg * Y)
    return np.array(out)


def main():
    r = Report()
    x = c.flood_record()
    a, b = m.gumbel_fit_mle(x)
    here = both(x)
    r.line(f"this record: line {here[0]:.2f} m, ML {here[1]:.2f} m, difference {here[0] - here[1]:.2f} m")
    rng = np.random.default_rng(4207)
    r1 = [a - b * np.log(-np.log(rng.random(30))) for _ in range(B)]
    r2 = [c.flood_record(seed=100000 + i) for i in range(B)]
    s1, s2 = (np.array([both(v) for v in q]) for q in (r1, r2))
    g1 = {"spr_fit": gringorten(r1), "spr_true": gringorten(r2)}
    truth = float(c.flood_truth(1e4))
    out = {}
    for key, nm, s, t in (("spr_fit", "records from the fitted Gumbel law", s1, a + b * Y), ("spr_true", "records from the law of the river", s2, truth)):
        d = s[:, 0] - s[:, 1]
        r.line()
        r.line(f"{nm}: true 10,000-year level {t:.2f} m")
        rows = []
        for k, meth in enumerate(("line on paper", "ML")):
            lo, hi = np.percentile(s[:, k], [2.5, 97.5])
            rows.append([meth, s[:, k].mean(), s[:, k].std(ddof=1), lo, hi, hi - lo, 100 * (s[:, k] < t).mean()])
        r.table(["method", "mean", "sd", "2.5 %", "97.5 %", "width", "below truth %"], rows, ["s"] + [".2f"] * 5 + [".0f"])
        big = float((np.abs(d) >= here[0] - here[1]).mean())
        r.line(f"difference of the two: mean {d.mean():.2f}, sd {d.std(ddof=1):.2f} m; as large as here or larger in {100 * big:.0f} % of records")
        dg = g1[key] - s[:, 1]
        r.line(f"  line above ML in {100 * (d > 0).mean():.0f} % of records; correlation of the two answers {np.corrcoef(s.T)[0, 1]:.2f}")
        r.line(f"  rms error: line {math.sqrt(((s[:, 0] - t) ** 2).mean()):.2f}, ML {math.sqrt(((s[:, 1] - t) ** 2).mean()):.2f} m")
        r.line(f"  line with the Gringorten rule minus ML: mean {dg.mean():.2f} m, {100 * (dg >= here[0] - here[1]).mean():.0f} % as large as here")
        out[key + "_more"] = [float((d > 0).mean()), float(np.corrcoef(s.T)[0, 1]), float(dg.mean())]
        out[key] = [[float(v) for v in q[1:]] for q in rows] + [float(d.mean()), float(d.std(ddof=1)), big]
    c.publish(spr_here=[float(v) for v in here], **out)
    e = np.arange(6.0, 15.01, 0.5)
    h = np.histogram(s1[:, 1], bins=e)[0] / B
    h2 = np.histogram(s1[:, 0], bins=e)[0] / B
    write_csv(c.csv("spread"), ["x", "ml", "line"], [[e[i], h[i], h2[i]] for i in range(len(h))] + [[e[-1], 0.0, 0.0]])
    # one hundred records of the river, each with the second engineer's own 95 % interval
    rows, hit = [], 0
    fac = math.sqrt(m.var_factor(Y) / 30)
    allhit = 0
    for i, v in enumerate(r2):
        a2, b2 = m.gumbel_fit_mle(v)
        lo, hi = a2 + b2 * Y - 1.96 * b2 * fac, a2 + b2 * Y + 1.96 * b2 * fac
        ok = lo <= truth <= hi
        allhit += ok
        if i < 100:
            rows.append([i + 1, lo, hi, int(ok)])
            hit += ok
    write_csv(c.csv("cover"), ["i", "lo", "hi", "ok"], rows)
    r.line()
    r.line(f"the ML answer +- 1.96 standard errors contains the river's level in {hit} of the first 100 records, {100 * allhit / B:.0f} % of all {B}")
    c.publish(spr_cover=[int(hit), float(allhit / B)])
    # length of record that would bring the ML sd at 10^4 a down to 0.25 m
    f = m.var_factor(Y)
    r.line()
    for n in (30, 100, 300, 1000):
        r.line(f"record of {n} years: standard error of the ML level {b * math.sqrt(f / n):.2f} m (Gumbel law assumed)")
    c.publish(spr_se=[b * math.sqrt(f / n) for n in (30, 100, 300, 1000)])
    r.save(c.out("l_spread"))


if __name__ == "__main__":
    main()
