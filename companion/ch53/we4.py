"""WE 53-4: RACI validity and role load for an invented organisation (A-1047,
tag c). Method only; no real organisation, no security detail."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
# [start: solve]
roles = ["Owner", "Programme lead", "I&C engineer", "Operations", "Supplier",
         "Regulator"]
rows_all = 5 ** len(roles)
rows_valid = len(roles) * (4 ** (len(roles) - 1) - 3 ** (len(roles) - 1))
mat = {
    "policy": {"Owner": "A", "Programme lead": "R", "Regulator": "I"},
    "zone grading": {"Programme lead": "A", "I&C engineer": "A", "Owner": "C"},
    "supplier requirements": {"Programme lead": "R", "Supplier": "C",
                              "Owner": "I"},
    "decommissioning": {"Owner": "A", "Programme lead": "A",
                        "Operations": "R"},
}
bad = m.raci_problems(mat)
# [end: solve]
r.kv("rows possible / valid", f"{rows_all} / {rows_valid}", "")
r.kv("fraction valid", rows_valid / rows_all, ".4f")
r.kv("hand 6 x (4^5 - 3^5)", 6 * (1024 - 243), "d")
r.line("excerpt of four activities, problems:")
for b in bad:
    r.line("  " + b)
mat["zone grading"]["I&C engineer"] = "R"
mat["supplier requirements"]["Programme lead"] = "A"
mat["supplier requirements"]["I&C engineer"] = "R"
mat["decommissioning"]["Programme lead"] = "R"
r.kv("problems after repairs", len(m.raci_problems(mat)), "d")
n = m.audit_sample_size(c.GV["audit_defect_rate"], c.GV["audit_confidence"])
r.kv("audit sample, zero-acceptance", n, "d")
r.kv("hand ln(0.05)/ln(0.95)", math.log(0.05) / math.log(0.95), ".3f")
r.kv("acceptance chance at 1 percent true rate", 0.99 ** n, ".4f")
r.save(c.out("we4"))
c.publish(we4_valid_frac=rows_valid / rows_all, we4_n=n)
