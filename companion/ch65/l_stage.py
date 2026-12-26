r"""Lessons c-claims and c-system: the six milestones as a chain of claims, and the twelve systems with
their supplier-consumer edges (A-1280, A-1281).  Raw strings only."""
import math

import common as c
import model as m
from common import Rep as Report

ST, SY = c.ST, c.SY
MAIN = __name__ == "__main__"


# [start: stages]
def stage_tasks():
    """Milestone phases as CPM tasks: (name, weeks, prerequisites)."""
    return [(k, ST["weeks"][k], ST["needs"].get(k, [])) for k in ST["ids"]]
# [end: stages]


def claims():
    r = Report()
    res, length, order = m.cpm(stage_tasks())
    r.line("six milestones: prerequisites, phase length, slack (A-1280)")
    rows = []
    for k in ST["ids"]:
        rows.append([k, len(m.closure(ST["needs"], k)), ST["weeks"][k],
                     res[k]["ES"], res[k]["EF"], res[k]["TF"],
                     ST["evidence_items"][k]])
    r.table(["claim", "all prereq", "weeks", "ES", "EF", "TF", "items"], rows,
            ["", "d", ".0f", ".0f", ".0f", ".0f", "d"])
    r.line()
    r.kv("total weeks along the longest chain", length, ".0f", "weeks")
    r.kv("critical milestones", len(m.critical_names(res)))
    tot = sum(ST["evidence_items"].values())
    r.kv("evidence items in all", tot)
    r.kv("share of items due by commissioning end",
         sum(ST["evidence_items"][k] for k in ("CC", "SV", "CM")) / tot, ".4f")
    r.kv("sum of all phase lengths (no overlap)", sum(ST["weeks"].values()),
         ".0f", "weeks")
    r.kv("overlap gained by running QL beside AU",
         sum(ST["weeks"].values()) - length, ".0f", "weeks")
    r.line()
    r.line("one failed claim: which milestones can no longer be claimed")
    rows = []
    for k in ST["ids"]:
        down = [j for j in ST["ids"] if k in m.closure(ST["needs"], j)]
        rows.append([k, len(down), " ".join(down) if down else "-"])
    r.table(["fails", "n blocked", "blocked milestones"], rows, ["", "d", ""])
    if MAIN:
        r.save(c.out("l_claims"))
    return res, length


def systems():
    r = Report()
    ids, sup = SY["ids"], SY["supplies"]
    n, e = len(ids), len(sup)
    pairs = n * (n - 1) // 2
    lv = m.levels(ids, sup)
    r.line("twelve systems and their supplier-consumer edges (A-1281)")
    r.kv("systems n", n)
    r.kv("edges E", e)
    r.kv("pairs n(n-1)/2", pairs)
    r.kv("edge share of pairs", e / pairs, ".4f")
    r.kv("tests: n system tests + E edge tests", n + e)
    r.kv("tests if every pair were tested", n + pairs)
    r.line()

    def desc(i):
        out, st = set(), [i]
        while st:
            x = st.pop()
            for a, b in sup:
                if a == x and b not in out:
                    out.add(b)
                    st.append(b)
        return out

    rows = []
    for i in ids:
        ind = sum(1 for a, b in sup if b == i)
        outd = sum(1 for a, b in sup if a == i)
        rows.append([i, lv[i], ind, outd, len(desc(i))])
    r.table(["sys", "level", "in", "out", "downstream"], rows,
            ["", "d", "d", "d", "d"])
    r.line()
    r.kv("number of levels", max(lv.values()) + 1)
    r.kv("systems at each level", " ".join(
        str(sum(1 for v in lv.values() if v == k))
        for k in range(max(lv.values()) + 1)))
    worst = max(ids, key=lambda i: len(desc(i)))
    r.kv("system whose failure blocks most others", worst)
    r.kv("systems blocked by it", len(desc(worst)))
    r.kv("share of the other systems", len(desc(worst)) / (n - 1), ".4f")
    if MAIN:
        r.save(c.out("l_system"))
    return lv, desc


if __name__ == "__main__":
    claims()
    systems()
