"""Lessons i-*: governance arithmetic. A RACI check, a zone-and-conduit REGISTER
check (a register of purposes and owners, not a network), and audit sampling.
Everything is invented (A-1047, tag c) and describes no real facility."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
roles = ["Owner", "Programme lead", "I&C engineer", "Operations", "Supplier", "Regulator"]
acts = ["policy", "asset register", "zone grading", "supplier requirements", "change control",
        "incident response", "training", "audit", "regulator reporting", "decommissioning"]
draft = {
    "policy": {"Owner": "A", "Programme lead": "R", "Regulator": "I"},
    "asset register": {"Programme lead": "A", "I&C engineer": "R", "Operations": "C"},
    "zone grading": {"Programme lead": "A", "I&C engineer": "A", "Owner": "C"},
    "supplier requirements": {"Programme lead": "R", "Supplier": "C", "Owner": "I"},
    "change control": {"I&C engineer": "R", "Operations": "C", "Programme lead": "A"},
    "incident response": {"Operations": "A", "I&C engineer": "R", "Programme lead": "C", "Regulator": "I"},
    "training": {"Programme lead": "A", "Operations": "R"},
    "audit": {"Owner": "A", "Programme lead": "R"},
    "regulator reporting": {"Owner": "A", "Programme lead": "R", "Regulator": "I"},
    "decommissioning": {"Owner": "A", "Programme lead": "A", "Operations": "R"},
}
r.kv("activities x roles", f"{len(acts)} x {len(roles)}", "")
bad = m.raci_problems(draft)
r.line("draft RACI, problems found:")
for b in bad:
    r.line("  " + b)
fixed = {k: dict(v) for k, v in draft.items()}
fixed["zone grading"]["I&C engineer"] = "R"
fixed["supplier requirements"]["Programme lead"] = "A"
fixed["supplier requirements"]["I&C engineer"] = "R"
fixed["decommissioning"]["Programme lead"] = "R"
bad2 = m.raci_problems(fixed)
r.kv("problems after the three repairs", len(bad2), "d")
r.line("load per role in the repaired matrix (A = accountable, R = responsible)")
for ro in roles:
    na = sum(1 for a_ in fixed.values() if "A" in a_.get(ro, ""))
    nr = sum(1 for a_ in fixed.values() if "R" in a_.get(ro, ""))
    nf = sum(1 for a_ in fixed.values() if ro in a_)
    r.line("  %-15s A %d   R %d   activities touched %d" % (ro, na, nr, nf))
filled = sum(len(v) for v in fixed.values())
r.kv("filled cells of 60", filled, "d")
r.kv("fraction of the matrix that is filled", filled / (len(roles) * len(acts)), ".3f")
labels = 5                                   # A, R, C, I or blank in each cell
cells = len(roles)
rows_all = labels ** cells
rows_valid = cells * (4 ** (cells - 1) - 3 ** (cells - 1))
r.kv("possible rows of the matrix (5 labels, 6 roles)", rows_all, "d")
r.kv("rows with exactly one A and at least one R", rows_valid, "d")
r.kv("fraction of rows that are valid", rows_valid / rows_all, ".4f")
r.kv("chance that 10 independent random rows are all valid", (rows_valid / rows_all) ** len(acts), ".3e")
r.line()
r.line("what a layer placed ON the response path costs (assumed numbers, A-1047)")
S = c.SP
q0 = m.channel_unavailability(c.LAM_DU, c.LAM_DD, c.T_PROOF, c.MTTR)
d_add = c.GV["layer_added_delay_s"]          # s added to the response chain (A-1047)
r.kv("added delay", d_add, ".3f", "s")
r.kv("added dynamic allowance r x delay", S["ramp_au_per_s"] * d_add, ".4f", "a.u.")
D_base = sum(c.RESP.values())
r.kv("relative lengthening of the response time", d_add / D_base, ".4f")
lam_add = c.GV["layer_series_lam_per_h"]      # per hour, one extra series element (A-1047)
dq = lam_add * c.T_PROOF / 2
r.kv("added undetected failure rate (series element)", lam_add, ".1e", "1/h")
r.kv("added unavailability lam T/2", dq, ".4e")
r.kv("relative to the channel q", dq / q0, ".4f")
r.kv("channel q with the element", q0 + dq, ".4e")
r.line("the same element OUTSIDE the path adds neither term to the channel")
r.line()
r.line("zone and conduit REGISTER (purposes and owners; grade 1 = most protected)")
zones = {"Z1": 1, "Z2": 2, "Z3": 3, "Z4": 4}
conduits = [
    ("C1", "Z1", "Z2", "owner A", "status data to supervision", "2026-06", True),
    ("C2", "Z2", "Z3", "owner B", "batch recipe release", "2025-01", True),
    ("C3", "Z3", "Z4", "owner C", "batch data to records", "2026-03", True),
    ("C4", "Z1", "Z4", "", "report export", "2026-05", False),
    ("C5", "Z2", "Z4", "owner B", "supplier maintenance", "2024-11", False),
]
today = "2026-12"
problems = []
for cid, a, b, owner, why, rev, just in conduits:
    gap = abs(zones[a] - zones[b])
    if not owner:
        problems.append(f"{cid}: no owner")
    if gap >= 2 and not just:
        problems.append(f"{cid}: grade gap {gap} without justification")
    y, mth = map(int, rev.split("-"))
    ty, tm = map(int, today.split("-"))
    age = (ty - y) * 12 + (tm - mth)
    if age > 12:
        problems.append(f"{cid}: review {age} months old")
r.kv("zones, conduits", f"{len(zones)}, {len(conduits)}", "")
for p in problems:
    r.line("  " + p)
r.kv("conduits with at least one problem", len({p.split(':')[0] for p in problems}), "d")
ages = {}
for cid, a, b, owner, why, rev, just in conduits:
    y, mth = map(int, rev.split("-"))
    ty, tm = map(int, today.split("-"))
    ages[cid] = (ty - y) * 12 + (tm - mth)
r.line("review age in months: " + ", ".join("%s %d" % (k, v) for k, v in ages.items()))
r.line("sensitivity of the count to the two thresholds (conduits with a problem)")
rows = []
for lim in (6, 12, 24):
    for gmin in (2, 3):
        bad_c = set()
        for cid, a, b, owner, why, rev, just in conduits:
            if not owner or (abs(zones[a] - zones[b]) >= gmin and not just) or ages[cid] > lim:
                bad_c.add(cid)
        rows.append([lim, gmin, len(bad_c), ",".join(sorted(bad_c))])
r.table(["age lim", "gap min", "count", "which"], rows, ["d", "d", "d", ""], [8, 8, 6, 14])
n_pairs = len(zones) * (len(zones) - 1) // 2
r.kv("possible zone pairs", n_pairs, "d")
r.kv("conduits beyond a spanning tree", len(conduits) - (len(zones) - 1), "d")
r.line()
r.line("audit sampling, zero-acceptance: smallest n with (1-p)^n <= 1-C")
p, C = c.GV["audit_defect_rate"], c.GV["audit_confidence"]
n = m.audit_sample_size(p, C)
r.kv("p, C", f"{p}, {C}", "")
r.kv("n (infinite population)", n, "d")
w = c.ch37()["wilks.n_95_95_first_order"]["value"]
r.kv("Chapter 37 key wilks.n_95_95_first_order", w, ".0f")
r.line("finite population of N records, D = ceil(p N) defective:")
for N in (60, 100, 200, 500, 2000):
    D = math.ceil(p * N)
    for ns in range(1, N + 1):
        if math.comb(N - D, ns) / math.comb(N, ns) <= 1 - C:
            break
    r.line(f"  N = {N:5d}, D = {D:3d}: n = {ns:3d}")
r.line("n by defect rate and confidence (zero defects allowed)")
rows = []
for pp in (0.10, 0.05, 0.02, 0.01):
    row = [pp]
    for CC in (0.90, 0.95, 0.99):
        row.append(m.audit_sample_size(pp, CC))
    row.append(3.0 / pp)
    rows.append(row)
r.table(["p", "C=0.90", "C=0.95", "C=0.99", "3/p"], rows, [".2f", "d", "d", "d", ".0f"], [6, 8, 8, 8, 6])
r.line("chance that a zero-defect sample of n = %d passes, by true defect rate:" % n)
for pt in (0.01, 0.02, 0.05, 0.10, 0.20):
    r.line("  true rate %.2f: P(accept) = %.4f" % (pt, (1 - pt) ** n))
for rr in (0, 1, 2):
    nn = 1
    while sum(math.comb(nn, j) * p ** j * (1 - p) ** (nn - j) for j in range(rr + 1)) > 1 - C:
        nn += 1
    r.line("  allowing %d defect(s) in the sample: n = %d" % (rr, nn))
r.save(c.out("l_gov"))
c.publish(gov_n=n, gov_wilks=w, gov_bad=len(bad), gov_bad2=len(bad2), gov_conduit_problems=len(problems))
