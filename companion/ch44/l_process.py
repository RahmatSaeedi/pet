"""Lesson c-process: a latent human-factors problem against the review stages."""
import common as c
import model as m
from homayoun.report import Report

S = c.R("hfe_stages")
det, g, base, esc = S["detect"], S["cost_growth"], S["base_cost"], S["escape_cost"]
names = ["task analysis", "HSI design", "mock-up", "integrated V&V", "operation"]

r = Report()
cost, surv, found = m.stage_escape(det, g, base, esc)
r.line("stage            p_i   reach   found   cost_i   share of cost")
reach = 1.0
rows = []
for i, (n, p) in enumerate(zip(names, det)):
    f = reach * p
    ci = f * base * g ** i
    rows.append((n, p, reach, f, base * g ** i, ci))
    reach *= (1 - p)
for n, p, rc, f, ck, ci in rows:
    r.line(f"{n:<15} {p:5.2f} {rc:7.4f} {f:7.4f} {ck:8.1f} {ci / cost:9.3f}")
r.line()
r.kv("survive all five stages", surv, ".5f")
r.kv("expected cost per problem", cost, ".3f")
r.kv("  of which escape term", surv * esc, ".3f")
# the same stages, but the early three skipped
cost2, surv2, _ = m.stage_escape(det[3:], g, base, esc)
r.kv("only the last two stages: survive", surv2, ".5f")
# growth must restart at the first stage used: costs g**3, g**4
cost3 = 0.0
s = 1.0
for i, p in zip((3, 4), det[3:]):
    cost3 += s * p * base * g ** i
    s *= 1 - p
cost3 += s * esc
r.kv("only the last two: expected cost", cost3, ".3f")
r.kv("ratio of the two plans", cost3 / cost, ".3f")
# one stage removed at a time
r.line()
r.line("remove one stage (others kept):")
for k in range(5):
    d = [p for j, p in enumerate(det) if j != k]
    cc = 0.0
    s = 1.0
    idx = [j for j in range(5) if j != k]
    for j, p in zip(idx, d):
        cc += s * p * base * g ** j
        s *= 1 - p
    cc += s * esc
    r.line(f"  without {names[k]:<15} cost {cc:8.3f}  survive {s:.5f}")
# sensitivity to the escape cost, both plans
r.line()
r.line("escape cost   full plan   last two   ratio   escape share (full plan)")
for ce in (100.0, 1000.0, 10000.0):
    c1, s1, _ = m.stage_escape(det, g, base, ce)
    c2 = 0.0
    s = 1.0
    for i, p in zip((3, 4), det[3:]):
        c2 += s * p * base * g ** i
        s *= 1 - p
    c2 += s * ce
    r.line(f"{ce:9.0f} {c1:12.3f} {c2:10.3f} {c2 / c1:7.3f} {s1 * ce / c1:10.3f}")
c.publish(process_cost=cost, process_survive=surv, process_cost_late=cost3)
r.save(c.out("l_process"))
