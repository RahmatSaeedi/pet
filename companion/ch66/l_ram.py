r"""Lesson c-ram: inherent, achieved and operational availability; the structure of the repair time;
maintainability.  The cyclotron chain MTBF and MTTR are READ from Chapter 5 (ram.*).  Raw strings only."""
import math

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
mtbf, mttr = c.CY_MTBF, c.CY_MTTR[1]
MT = c.MT
r = Report()
r.line("Availability of the on-site cyclotron chain (Chapter 5 inputs by name)")
r.kv("MTBF (Chapter 5)", mtbf, ".0f", "d")
r.kv("central MTTR (Chapter 5)", mttr, ".1f", "d")
Ai = m.a_inherent(mtbf, mttr)
r.kv("inherent A = MTBF/(MTBF+MTTR)", Ai, ".5f")
r.kv("Chapter 38 avail_ss, same inputs", c.m38.avail_ss(mtbf, mttr), ".5f")
r.line()
act, log_, adm = MT["active_share"] * mttr, MT["logistic_share"] * mttr, MT["admin_share"] * mttr
r.line("The 1.2 d split (shares are this chapter's teaching split)")
r.table(["part", "days", "share"], [["active repair", act, MT["active_share"]], ["wait for part", log_, MT["logistic_share"]],
                                    ["wait for people, paperwork", adm, MT["admin_share"]]], ["", ".3f", ".2f"])
r.line()
# [start: ao]
def operational(mtbf, mttr, pm_interval, pm_days):
    """A_o = uptime / (uptime + corrective + preventive down), one cycle."""
    cycle_pm = pm_days / pm_interval   # preventive downtime per calendar day
    corr = mttr / (mtbf + mttr)                   # corrective downtime share
    return (1 - corr) * (1 - cycle_pm)
# [end: ao]
Ao = operational(mtbf, mttr, MT["pm_interval_d"], MT["pm_duration_d"])
r.kv("preventive downtime share  PM/interval", MT["pm_duration_d"] / MT["pm_interval_d"], ".5f")
r.kv("operational A_o (corrective and PM)", Ao, ".5f")
r.kv("days lost per 250 working days: inherent", (1 - Ai) * 250, ".2f")
r.kv("days lost per 250 working days: operational", (1 - Ao) * 250, ".2f")
r.line()
r.line("What each share is worth: availability if that share were removed")
rows = []
for nm, d in (("active repair", act), ("wait for part", log_), ("wait for people", adm)):
    rows.append([nm, m.a_inherent(mtbf, mttr - d), m.a_inherent(mtbf, mttr - d) - Ai])
r.table(["removed", "A", "gain"], rows, ["", ".5f", ".5f"])
r.line()
s = MT["repair_log_sd"]
med = act / math.exp(0.5 * s * s)
r.line("Maintainability: active repair lognormal, log-sd %.1f, mean as above" % s)
r.kv("median of active repair", med, ".4f", "d")
w = MT["within_days"]
r.kv("P(active repair done within %.0f d)" % w, m.lognorm_cdf(w, med, s), ".5f")
r.kv("P(done within 0.5 d)", m.lognorm_cdf(0.5, med, s), ".5f")
r.kv("mean / median", act / med, ".4f")
r.kv("90 % repair time (z = 1.2816)", med * math.exp(1.2816 * s), ".4f", "d")
if MAIN:
    r.save(c.out("l_ram"))
c.publish(ram_Ai=Ai, ram_Ao=Ao, ram_act=act, ram_med=med, ram_p2=m.lognorm_cdf(w, med, s))
