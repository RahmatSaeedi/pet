r"""Lessons d-strategy and d-design: who carries the cost overrun, and who owns each requirement
(A-1224, A-1225; Chapter 40's A-791 read by name).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch62/l_contract.py"""
import math

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
CT = c.CT
C0, sig, k, rho = CT["C0"], CT["sigma"], CT["k_effort"], CT["rho_risk"]

# ---------------------------------------------------------------------- d-strategy
r = Report()
r.line("Sharing a cost overrun: owner share s, contractor share u = 1 - s (A-1224)")
r.kv("expected cost without extra effort C0", C0, ".1f", "cu")
r.kv("sd of the cost sigma", sig, ".1f", "cu")
r.kv("effort cost curvature k", k, ".2f")
r.kv("contractor risk aversion rho", rho, ".3f")
r.line()
# [start: contract]
def owner_cost(u):
    a = u / k                                  # contractor's best effort
    return (C0 - a) + 0.5 * k * a * a + 0.5 * rho * (u * sig) ** 2
u_star = 1.0 / (1.0 + k * rho * sig * sig)     # where d(owner_cost)/du = 0
# [end: contract]
rows = []
for s in CT["share_grid"]:
    u = 1.0 - s
    rows.append([s, u, m.effort(u, k), owner_cost(u), m.owner_sd(u, sig), m.contractor_sd(u, sig)])
r.table(["owner s", "contr u", "effort a", "owner cost", "owner sd", "contr sd"], rows,
        [".2f", ".2f", ".3f", ".3f", ".2f", ".2f"])
r.line()
r.kv("best contractor share u* = 1/(1+k rho sigma^2)", u_star, ".5f")
r.kv("owner cost at u*", owner_cost(u_star), ".4f", "cu")
r.kv("effort at u*", u_star / k, ".4f", "cu")
r.kv("owner cost, lump sum (u = 1)", owner_cost(1.0), ".4f", "cu")
r.kv("owner cost, cost plus (u = 0)", owner_cost(0.0), ".4f", "cu")
r.kv("saving of u* against the lump sum", owner_cost(1.0) - owner_cost(u_star), ".4f", "cu")
r.kv("saving of u* against cost plus", owner_cost(0.0) - owner_cost(u_star), ".4f", "cu")
# brute-force minimum on a fine grid: the same model, found without calculus
grid = [i / 100000.0 for i in range(100001)]
best = min(grid, key=owner_cost)
r.kv("grid minimum of the owner cost (step 1e-5)", best, ".5f")
r.line()
r.line("How the best share moves (closed form)")
rows = []
for sg in (5.0, 10.0, 15.0, 30.0):
    rows.append([sg, m.best_share(k, rho, sg)])
r.table(["sigma cu", "u*"], rows, [".1f", ".4f"])
rows = []
for rr in (0.0, 0.002, 0.01, 0.05):
    rows.append([rr, m.best_share(k, rr, sig)])
r.table(["rho", "u*"], rows, [".3f", ".4f"])
rows = []
for kk in (0.05, 0.2, 1.0, 5.0):
    rows.append([kk, m.best_share(kk, rho, sig)])
r.table(["k", "u*"], rows, [".2f", ".4f"])
if MAIN:
    r.save(c.out("l_contract"))
if MAIN:
    c.publish(u_star=u_star, owner_cost_ustar=owner_cost(u_star), owner_cost_lump=owner_cost(1.0),
              owner_cost_costplus=owner_cost(0.0), u_grid_min=best)

# ---------------------------------------------------------------------- d-design
r = Report()
RS = c.RS
r.line("Who owns each requirement? (A-1225)")
# [start: matrix]
M = RS["matrix"]
gaps, overlaps, rows_sum = m.gaps_overlaps(M)
col_sum = [sum(row[j] for row in M) for j in range(len(RS["parties"]))]
# [end: matrix]
r.table(["req"] + RS["parties"] + ["row sum"],
        [[RS["requirements"][i]] + M[i] + [rows_sum[i]] for i in range(len(M))],
        [""] + [".0f"] * (len(RS["parties"]) + 1))
r.line()
r.kv("requirements", len(M))
r.kv("gaps (row sum 0)", len(gaps))
r.kv("overlaps (row sum > 1)", len(overlaps))
r.kv("owned exactly once", sum(1 for s in rows_sum if s == 1))
r.kv("column sums (owner, vendor, integrator)", "  ".join(str(x) for x in col_sum))
r.line("gaps: " + ", ".join(RS["requirements"][i] for i in gaps))
r.line("overlaps: " + ", ".join(RS["requirements"][i] for i in overlaps))
r.line()
pe, d = RS["p_error"], RS["d_detect"]
# [start: undetected]
undet = [pe * (1.0 - d) ** k_r for k_r in rows_sum]
total = sum(undet)
# [end: undetected]
r.kv("error probability per requirement", pe, ".2f")
r.kv("detection probability per responsible reviewer", d, ".2f")
r.kv("expected undetected errors, as assigned", total, ".4f")
r.kv("  from the gaps", sum(u for u, k_r in zip(undet, rows_sum) if k_r == 0), ".4f")
r.kv("  from the singly owned", sum(u for u, k_r in zip(undet, rows_sum) if k_r == 1), ".4f")
r.kv("  from the overlaps", sum(u for u, k_r in zip(undet, rows_sum) if k_r > 1), ".4f")
fixed = [1 if s == 0 else s for s in rows_sum]
r.kv("every gap given ONE owner", m.expected_undetected(fixed, pe, d), ".4f")
r.kv("... and every overlap cut to ONE owner", m.expected_undetected([1] * len(M), pe, d), ".4f")
r.kv("all requirements owned by two reviewers", m.expected_undetected([2] * len(M), pe, d), ".4f")
r.line()
rc = c.NC40["relative_cost"]
r.line("Chapter 40's cost ladder (A-791): relative cost of fixing one error by stage")
r.line("  " + "  ".join(f"{s}={v}" for s, v in zip(c.NC40["stages_en"], rc)))
r.kv("expected undetected errors found at construction", total, ".4f")
r.kv("their cost if found at construction (x25 of a design fix)", total * rc[2], ".3f")
r.kv("their cost if found at procurement (x5)", total * rc[1], ".3f")
r.kv("cost of leaving the 2 gaps ownerless, at construction", sum(u for u, k_r in zip(undet, rows_sum)
                                                              if k_r == 0) * rc[2], ".3f")
if MAIN:
    r.save(c.out("l_design"))
if MAIN:
    c.publish(undet_total=total, undet_fixed=m.expected_undetected(fixed, pe, d),
              undet_all_one=m.expected_undetected([1] * len(M), pe, d))
