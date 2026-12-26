r"""Lessons e-net, e-loop, e-res: the commissioning network on Chapter 62's critical-path routine, hold
points and evidence review as constraints, retest loops, and a limited number of crews (A-1285 ... A-1287).
Raw strings only."""
import math
import random

import common as c
import model as m
from common import Rep as Report
from homayoun.chapters import load

NW, RT, CR, MC = c.NW, c.RT, c.CR, c.MC
MAIN = __name__ == "__main__"


def length_of(**kw):
    res, L, _ = m.cpm(c.system_tasks(**kw))
    return L, res


def net():
    r = Report()
    c62 = load(62, "common")
    L62 = m.cpm(c62.TASKS)[1]
    r.line("Chapter 62's package through Chapter 62's routine (re-run)")
    r.kv("project length of the procurement package", L62, ".0f", "d")
    r.line()
    tasks = c.system_tasks()
    res, L, order = m.cpm(tasks)
    crit = m.critical_names(res)
    r.line("commissioning network of A-1285 (days from accepted dossiers)")
    r.kv("activities", len(tasks))
    r.kv("systems", len(c.SY["ids"]))
    r.kv("length with both witness holds", L, ".0f", "d")
    L0, res0 = length_of(with_holds=False)
    r.kv("length with no holds", L0, ".0f", "d")
    r.kv("cost of the two holds", L - L0, ".0f", "d")
    r.kv("critical activities with holds", len(crit))
    r.kv("critical activities without holds",
         len(m.critical_names(res0)))
    r.line()
    r.line("critical path with holds:")
    r.line("  " + " > ".join(n for n in order if n in crit))
    r.line("critical path without holds:")
    r.line("  " + " > ".join(n for n in m.cpm(c.system_tasks(with_holds=False))[2]
                              if n in m.critical_names(res0)))
    r.line()
    r.line("early start of the held tests, with and without the hold")
    rows = []
    for i in NW["witness_slot_day"]:
        rows.append([i, res0[f"test_{i}"]["ES"], res[f"test_{i}"]["ES"],
                     NW["witness_slot_day"][i], res[f"wait_{i}"]["TF"]])
    r.table(["sys", "ES no hold", "ES hold", "slot day", "TF of slot"], rows,
            ["", ".0f", ".0f", ".0f", ".0f"])
    r.line()
    r.line("sweep of the HV witness slot, DR slot fixed at its value")
    rows = []
    for day in (0, 23, 30, 40, 46, 50, 60, 70):
        s = dict(NW["witness_slot_day"])
        s["HV"] = day
        rows.append([day, length_of(slots=s)[0]])
    r.table(["HV slot day", "length d"], rows, ["d", ".0f"])
    r.line()
    r.line("sweep of the DR witness slot, HV slot fixed at its value")
    rows = []
    for day in (0, 50, 61, 70, 75, 80, 90):
        s = dict(NW["witness_slot_day"])
        s["DR"] = day
        rows.append([day, length_of(slots=s)[0]])
    r.table(["DR slot day", "length d"], rows, ["d", ".0f"])
    r.line()
    zero = {i: 0 for i in c.SY["ids"]}
    r.kv("length if every evidence review took 0 days (holds kept)",
         length_of(review_days=zero)[0], ".0f", "d")
    r.kv("length if every evidence review took 0 days (no holds)",
         length_of(review_days=zero, with_holds=False)[0], ".0f", "d")
    if MAIN:
        r.save(c.out("l_net"))
    return L, L0


def loop():
    r = Report()
    ids = c.SY["ids"]
    q, rf, mx = RT["q_fail"], RT["rework_fraction"], RT["max_attempts"]
    r.line("retest loop: expected duration of each functional test (A-1286)")
    rows = []
    de = {}
    for i in ids:
        d = NW["test_days"][i]
        de[i] = m.expected_duration(d, q[i], rf)
        rows.append([i, d, q[i], m.expected_attempts(q[i]), de[i],
                     math.sqrt(m.var_duration(d, q[i], rf))])
    r.table(["sys", "d", "q", "attempts", "E[dur]", "sd"], rows,
            ["", ".0f", ".2f", ".3f", ".2f", ".2f"])
    r.line()
    Ld, _ = length_of()
    Le, rese = length_of(durations=de)
    r.kv("length with planned durations", Ld, ".1f", "d")
    r.kv("length with expected durations", Le, ".2f", "d")
    r.kv("added by the expected retests", Le - Ld, ".2f", "d")
    r.line()
    tasks = c.system_tasks()
    names = [t[0] for t in tasks]
    n = MC["n"]
    rng = random.Random(MC["seed"])
    lens = []
    hit = {k: 0 for k in names}
    # [start: mc]
    for _ in range(n):
        dur = {i: m.sample_duration(rng, NW["test_days"][i], q[i], rf, mx)
               for i in ids}
        t = c.system_tasks(durations=dur)
        rr, L, _o = m.cpm(t)
        lens.append(L)
        for k in m.critical_names(rr, tol=1e-6):
            hit[k] += 1
    # [end: mc]
    lens.sort()
    mean = sum(lens) / n
    sd = math.sqrt(sum((x - mean) ** 2 for x in lens) / (n - 1))
    r.line(f"Monte Carlo: attempts capped at {mx}, same seed every run")
    r.kv("histories n", n)
    r.kv("mean length", mean, ".2f", "d")
    r.kv("standard error of the mean", sd / math.sqrt(n), ".2f", "d")
    r.kv("sd of length", sd, ".2f", "d")
    r.kv("P(length <= planned)", sum(1 for x in lens if x <= Ld) / n, ".4f")
    r.kv("P(length <= expected-duration CPM)",
         sum(1 for x in lens if x <= Le) / n, ".4f")
    for pc in (50, 80, 90):
        r.kv(f"percentile {pc}", lens[int(pc / 100 * n)], ".1f", "d")
    r.line()
    r.line("probability of being critical (planned: * on the planned path)")
    pc0 = set(m.critical_names(m.cpm(tasks)[0]))
    rows = []
    for k in names:
        p = hit[k] / n
        if p >= 0.05:
            rows.append(["*" if k in pc0 else "", k, p,
                         math.sqrt(p * (1 - p) / n)])
    rows.sort(key=lambda x: -x[2])
    r.table(["plan", "activity", "P(crit)", "se"], rows, ["", "", ".4f", ".4f"])
    r.line()
    r.line("what sets the merge bias: every failure probability times a factor")
    nsw = 5000
    rows = []
    for f in (0.0, 0.5, 1.0, 2.0):
        qf = {i: min(q[i] * f, 0.9) for i in ids}
        dexp = {i: m.expected_duration(NW["test_days"][i], qf[i], rf) for i in ids}
        Lef, _x = length_of(durations=dexp)
        rg = random.Random(MC["seed"] + 1)
        ls = []
        for _ in range(nsw):
            dur = {i: m.sample_duration(rg, NW["test_days"][i], qf[i], rf, mx) for i in ids}
            ls.append(m.cpm(c.system_tasks(durations=dur))[1])
        mu = sum(ls) / nsw
        sdv = math.sqrt(sum((x - mu) ** 2 for x in ls) / (nsw - 1))
        rows.append([f, Lef, mu, mu - Lef, sdv / math.sqrt(nsw), sum(1 for x in ls if x <= Ld) / nsw])
    r.table(["factor", "CPM expected", "MC mean", "bias", "se", "P(<= plan)"], rows,
            [".1f", ".2f", ".2f", ".2f", ".2f", ".3f"])
    r.kv("histories per row", nsw)
    if MAIN:
        r.save(c.out("l_loop"))
    return mean, sd, Le


def crews():
    r = Report()
    tasks = c.system_tasks()
    names = {t[0] for t in tasks if t[0].startswith("test_") or t[0] == "itest"}
    res0, cp, _o = m.cpm(tasks)
    head = min(res0[n]["ES"] for n in names)
    tail = min(cp - res0[n]["EF"] for n in names)
    work = sum(t[1] for t in tasks if t[0] in names)
    r.line("limited test crews: only functional and integrated tests need a crew")
    r.kv("critical path length (unlimited crews)", cp, ".0f", "d")
    r.kv("total crew-days of testing", work, ".0f", "d")
    r.kv("earliest start of any crew task (head)", head, ".0f", "d")
    r.kv("shortest work left after any crew task (tail)", tail, ".0f", "d")
    r.line()
    rng = random.Random(MC["seed"])
    rows = []
    out = {}
    for R in CR["crews"]:
        g, gstart, gfin = m.list_schedule(tasks, R, crew_names=names)
        best = g
        lens, bst = [], None
        for _ in range(CR["n_random_lists"]):
            pr = {n: rng.random() for n in (t[0] for t in tasks)}
            sc = m.list_schedule(tasks, R, priority=pr, crew_names=names)
            lens.append(sc[0])
            if sc[0] < best:
                best, bst = sc[0], sc
        if R == 1:
            one = (g, gstart, gfin, best, bst, sorted(lens))
        lb = max(cp, head + math.ceil(work / R) + tail)
        rows.append([R, lb, g, best, g - lb, best - lb])
        out[R] = (lb, g, best)
    r.table(["crews", "lower b.", "greedy", "best list", "gap g", "gap b"],
            rows, ["d", ".0f", ".0f", ".0f", ".0f", ".0f"])
    r.line()
    r.kv("random lists tried per crew count", CR["n_random_lists"])
    g1, gs1, gf1, b1, bst1, ls = one
    r.line()
    r.line("one crew: where the days go")
    nl = len(ls)
    r.kv("random lists, one crew: minimum", ls[0], ".0f", "d")
    for q in (10, 50, 90):
        r.kv(f"  percentile {q}", ls[int(q / 100 * (nl - 1))], ".0f", "d")
    r.kv("  maximum", ls[-1], ".0f", "d")
    r.kv("  mean", sum(ls) / nl, ".1f", "d")
    r.kv("  share of lists no longer than the chain rule", sum(1 for x in ls if x <= g1) / nl, ".3f")
    order_g = sorted((n for n in names), key=lambda n: gs1[n])
    gap_g = (max(gf1[n] for n in names) - min(gs1[n] for n in names)) - work
    r.kv("greedy: crew idle between its first and last task", gap_g, ".0f", "d")
    if bst1 is not None:
        bs, bf = bst1[1], bst1[2]
        gap_b = (max(bf[n] for n in names) - min(bs[n] for n in names)) - work
        r.kv("best random list: crew idle between first and last task", gap_b, ".0f", "d")
        r.line("order of the first five crew tasks, greedy:        " + " ".join(order_g[:5]))
        order_b = sorted(names, key=lambda n: bs[n])
        r.line("order of the first five crew tasks, best list:     " + " ".join(order_b[:5]))
    if MAIN:
        r.save(c.out("l_crews"))
    return out


if __name__ == "__main__":
    net()
    loop()
    crews()
