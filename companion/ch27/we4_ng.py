"""WE 27-4 (A): low-specific-activity (n,gamma) Mo-99 and the generator consequence."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report
from l_ng import solve as ng


# [start: solve]
def solve():
    out = []
    for t_d in (2.0, 5.0, 7.0):
        s = ng(t_d)
        out.append((t_d, s["sa"] / c.CI, s["sa_enr"] / c.CI))
    s = ng()
    sa_nat = s["sa"] / c.CI
    eop = model.from_six_day(1.0, c.T_MO_H)                 # Ci per six-day Ci
    sa_fis = float(data.reg("nea27.sa_fission_min"))
    mass_ci_ng = 1.0 / sa_nat                                # g of Mo per Ci
    mass_ci_fis = 1.0 / sa_fis
    return s, out, eop, mass_ci_ng, mass_ci_fis, sa_nat, sa_fis
# [end: solve]


def main():
    s, out, eop, m_ng, m_fis, sa_nat, sa_fis = solve()
    r = Report()
    r.line("WE 27-4: specific activity of (n,gamma) Mo-99")
    r.kv("rate per Mo-98 atom, trap", s["rate"], ".4e", "1/s")
    r.kv("sigma_0 share of the rate", s["th_share"], ".3f")
    r.kv("natural Mo, 5 d: A/m", sa_nat, ".3f", "Ci/g")
    r.kv("carrier-free Mo-99", s["cf"] / c.CI, ".3e", "Ci/g")
    r.kv("A/m as a fraction of carrier-free", sa_nat * c.CI / s["cf"], ".3e")
    r.line()
    r.table(["T d", "natural Ci/g", "98 % Mo-98 Ci/g"], [list(x) for x in out],
            [".0f", ".3f", ".3f"])
    r.line()
    r.kv("Mo mass per Ci of Mo-99, (n,gamma)", m_ng, ".3f", "g/Ci")
    r.kv("Mo mass per Ci of Mo-99, fission", m_fis * 1000, ".3f", "mg/Ci (upper)")
    r.kv("ratio of masses for equal activity", m_ng / m_fis, ".0f")
    r.kv("EOP Ci per six-day Ci", eop, ".3f")
    r.kv("Mo mass per six-day Ci, (n,gamma)", m_ng * eop, ".3f", "g")
    r.kv("Mo mass per six-day Ci, fission", m_fis * eop * 1000, ".3f", "mg (upper)")
    r.kv("Mo mass for 10 000 six-day Ci", m_ng * eop * c.DEMAND_WEEK / 1000, ".1f", "kg")
    r.kv("published (n,gamma) range", "1 - 10", "s", "Ci/g")
    # cross-check with Chapter 25's hand-over, read by name (7 d, natural Mo)
    key = "mo_ng.Mo-99.phi_th_trap.eob.SA_over_SAfree"
    ch25 = c.load(25, "handover").load()[key]["value"]
    mine = out[2][1] * c.CI / s["cf"]
    r.kv("Ch 25 SA / carrier-free (7 d)", ch25, ".4e")
    r.kv("this chapter, 7 d", mine, ".4e")
    r.kv("ratio", mine / ch25, ".4f")
    r.save("companion/ch27/expected/we4_ng.txt")


if __name__ == "__main__":
    main()
