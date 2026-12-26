r"""Lesson j-comp: competency matrix, single points of failure, headcount for cover, and capture-recapture of record
audits (A-1311, A-1313).  Chapter 41's lincoln_petersen and chapman are read by name.  Raw strings only."""
import math
import random

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
ST, RE = c.ST, c.RE
tasks, Q = ST["tasks"], ST["qualified"]
NP = int(ST["persons"])
pa, mn = ST["p_absent"], int(ST["min_cover"])
r = Report()
r.line("Competency matrix: %d persons, %d tasks (A-1311)" % (NP, len(tasks)))
cnt = [sum(Q[p][j] for p in range(NP)) for j in range(len(tasks))]
rows = [[tasks[j], cnt[j], "SPOF" if cnt[j] == 1 else ("thin" if cnt[j] < mn + 1 else "ok")] for j in range(len(tasks))]
r.table(["task", "qualified", "status"], rows, ["", ".0f", ""])
r.kv("persons per task, mean", sum(cnt) / len(cnt), ".2f")
r.kv("tasks held by exactly one person", sum(1 for x in cnt if x == 1))
r.kv("tasks held by fewer than %d" % (mn + 1), sum(1 for x in cnt if x < mn + 1))
per = [sum(Q[p]) for p in range(NP)]
r.kv("tasks per person, mean", sum(per) / NP, ".2f")
r.line()
r.line("Each person absent with probability %.2f, independently" % pa)
# [start: cover]
def p_cover(n_q, need, p_absent):
    """P(at least `need` of n_q qualified persons are present)."""
    return m.p_at_least(n_q, need, 1 - p_absent)
# [end: cover]
rows = []
for j in range(len(tasks)):
    rows.append([tasks[j], cnt[j], p_cover(cnt[j], 1, pa), p_cover(cnt[j], mn, pa)])
r.table(["task", "qualified", "P(>=1 present)", "P(>=%d present)" % mn], rows, ["", ".0f", ".5f", ".5f"])
r.line()
r.line("Headcount that makes P(at least m present) reach the target %.2f" % ST["p_target"])
rows = [[mm, m.min_headcount(mm, pa, ST["p_target"]), m.min_headcount(mm, 0.05, ST["p_target"]),
         m.min_headcount(mm, 0.30, ST["p_target"])] for mm in (1, 2, 3)]
r.table(["m needed", "n at 0.15", "n at 0.05", "n at 0.30"], rows, [".0f", ".0f", ".0f", ".0f"])
r.kv("shift of %d needed: n for target" % ST["shift_min"], m.min_headcount(int(ST["shift_min"]), pa, ST["p_target"]))
r.line()
n1, n2, mm = int(RE["n1"]), int(RE["n2"]), int(RE["m"])
lp = c.m41.lincoln_petersen(n1, n2, mm)
ch = c.m41.chapman(n1, n2, mm)
r.line("Two audits of records: capture-recapture (A-1313, Chapter 41)")
r.kv("found by audit 1", n1)
r.kv("found by audit 2", n2)
r.kv("found by both", mm)
r.kv("distinct defects found", n1 + n2 - mm)
r.kv("Lincoln-Petersen total", lp, ".1f")
r.kv("Chapman total", ch, ".1f")
r.kv("estimated still undetected (Chapman)", ch - (n1 + n2 - mm), ".1f")
rnd = random.Random(int(RE["seed"]))
NT = int(RE["trials"])
r.line()
r.line("Simulation: 40 true defects, two audits each finding 0.55 on average")
rows = []
res = {}
for cv in RE["het_cv"]:
    ests, dist = [], []
    for _ in range(NT):
        n1_, n2_, m_ = c.m41.capture_trial(40, 0.55, 0.55, cv, rnd)
        if m_ > 0:
            ests.append(c.m41.chapman(n1_, n2_, m_))
            dist.append(n1_ + n2_ - m_)          # defects the two audits between them actually saw
    mean = sum(ests) / len(ests)
    md = sum(dist) / len(dist)
    sd = math.sqrt(sum((x - mean) ** 2 for x in ests) / (len(ests) - 1))
    se = sd / math.sqrt(len(ests))
    res[cv] = (mean, se, len(ests), md)
    rows.append([cv, mean, se, md, mean - md, 40 - md, (mean - 40) / 40])
r.table(["cv", "mean Chapman", "se", "distinct", "unseen implied", "unseen true", "bias"],
        rows, [".1f", ".2f", ".3f", ".2f", ".2f", ".2f", ".3f"])
r.kv("trials kept (m > 0) per row", res[0.0][2])
if MAIN:
    r.save(c.out("l_comp"))
c.publish(comp_spof=sum(1 for x in cnt if x == 1), comp_lp=lp, comp_chapman=ch, comp_n_headcount_1=m.min_headcount(1, pa, ST["p_target"]),
          comp_n_headcount_3=m.min_headcount(3, pa, ST["p_target"]),
          comp_het0=res[0.0][0], comp_het0_se=res[0.0][1], comp_het1=res[1.0][0], comp_het1_se=res[1.0][1])
