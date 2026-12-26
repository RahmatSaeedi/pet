r"""Chapter 72 checks: one quantity, two ways.  Model and inputs are the same on both sides; what differs is named in
gen_tables.WORDS.  Simulated rows carry their standard error.  Raw strings only."""
import itertools
import json
import math
import os

import common as c
import l_sheet as s
import model as m
from homayoun.report import ROOT

SEED, BIG = c.PZ["seed"], 200000
rows = []


def add(key, a, b, n=0, se=0.0):
    rows.append({"key": key, "a": float(a), "b": float(b), "n": int(n), "se": float(se)})


def sim(f, n=BIG):
    g = m.rng(SEED)
    t = t2 = 0.0
    for _ in range(n):
        x = f(g)
        t, t2 = t + x, t2 + x * x
    mu = t / n
    return mu, math.sqrt((t2 / n - mu * mu) / (n - 1))


def build():
    rows.clear()
    N, T = s.N, c.F18
    _, left = m.walk(s.A0, [s.D] * N, s.DT, T)                      # from vial to patient, step by step
    add("left", (s.A0 - s.D * m.total(5, s.DT, T)) * 2 ** (-5 * s.DT / T), left)
    # every choice of six of the eight turns (nobody needs to go first): is there one that fits?
    cost = [min(sum(m.share(k, s.DT, T) for k in q) for q in itertools.combinations(range(N), j)) for j in range(N + 1)]
    add("turns", s.answer(), max(j for j in range(N + 1) if cost[j] <= N))
    I = c.IF
    mu, se = sim(lambda g: float((g.random() < I["take"]) != (g.random() < I["take"])))
    add("one", m.owners(I["take"], I["take"])[1], mu, BIG, se)
    V = c.VE

    def late(g):
        x = g.gauss(V["assumed_kW"], V["sd_kW"])
        return sum(d for q, d in zip(V["margin"], V["redo_days"]) if x > V["assumed_kW"] * (1 + q))
    mu, se = sim(late)
    add("redo", sum(d * m.p_over(q * V["assumed_kW"], V["sd_kW"]) for q, d in zip(V["margin"], V["redo_days"])), mu, BIG, se)
    sd = c.SI["sd"]
    var, se = sim(lambda g: sum(g.gauss(0, x) for x in sd) ** 2)
    add("site", m.quad(sd), math.sqrt(var), BIG, se / (2 * m.quad(sd)))
    G = c.GR
    mu, se = sim(lambda g: float(sum([g.gauss(G["base"], c.SD_GROW)] + [G["request"]] * 5) <= G["base"] + G["contingency"]))
    add("growth", m.conf(G["contingency"] - 5 * G["request"], c.SD_GROW), mu, BIG, se)
    # people one by one: each takes an hour of whatever has already come (40 h a week)
    todo, h, P = 0, 0, c.CR["people"]
    while h < 40 * len(c.DEMAND) or todo > 0:
        if h % 40 == 0 and h // 40 < len(c.DEMAND):
            todo += 40 * c.DEMAND[h // 40]
        todo -= min(P, todo)
        h += 1
    add("crew", m.crew_bound(c.DEMAND, P), h / 40)
    R = c.RE
    g, bad, signed = m.rng(SEED), 0, 0
    for _ in range(5 * BIG):
        f = g.random() < R["prior"]
        if all(not (f and g.random() < R["find"]) for _ in range(R["readers"])):
            signed, bad = signed + 1, bad + f
    p = bad / signed
    add("bayes", m.posterior(R["prior"], (1 - R["find"]) ** R["readers"]), p, 5 * BIG, math.sqrt(p * (1 - p) / signed))
    n, rho = R["readers"], R["rho"]

    def mean4(g):
        u = math.sqrt(rho) * g.gauss(0, 1)
        return (u + math.sqrt(1 - rho) * sum(g.gauss(0, 1) for _ in range(n)) / n) ** 2
    v, se = sim(mean4)
    add("neff", m.n_eff(n, rho), 1 / v, BIG, se / v ** 2)
    return rows


if __name__ == "__main__":
    build()
    r = c.Rep()
    for x in rows:
        z = f"{(x['a'] - x['b']) / x['se']:+.2f} se (n {x['n']}, se {x['se']:.2e})" if x["n"] else f"{x['a'] - x['b']:+.2e}"
        r.line(f"{x['key']:8s} {x['a']:.5f} {x['b']:.5f}  {z}")
    r.save(c.out("checks"))
    with open(os.path.join(ROOT, "companion", "ch72", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"rows": rows}, fh, indent=1)
