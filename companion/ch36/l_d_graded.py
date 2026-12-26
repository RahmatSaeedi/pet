"""Lesson sec-ch36-d-graded: the three-rung ladder (100 kW, 10 MW, 3000 MW)
and what scales with power. Output: expected/l_d_graded.txt"""
import math
import numpy as np
import common as c
from common import Report, data, m


# [start: solve]
def ladder():
    P_hrr = c.P_NOM
    rungs = {"low": c.a36("low_power_reference")["thermal_kW"] * 1e3,
             "HRR": P_hrr,
             "ref": c.a36("reference_power_reactor")["thermal_MW"] * 1e6}
    F_hrr = c.fission_rate()
    lam = math.log(2) / data.half_life("I-131", "s")
    y = c.cumulative_yield("I-131")
    d0 = c.ch22().ratio(np.array([0.0]))[0]
    T = c.ch22().T1
    rows = {}
    for k, P in rungs.items():
        F = F_hrr * P / P_hrr
        rows[k] = dict(P=P, F=F, A_I=m.saturation_activity(F, y, lam, T),
                       decay_kW=d0 * P / 1e3)
    return rows
# [end: solve]


def main():
    r = Report()
    rows = ladder()
    r.table(["rung", "P (MW)", "F (1/s)", "I-131 (Bq)", "decay (kW)"],
            [[k, v["P"] / 1e6, v["F"], v["A_I"], v["decay_kW"]]
             for k, v in rows.items()],
            ["s", ".4g", ".3e", ".3e", ".4g"])
    r.line()
    a, b = rows["ref"], rows["HRR"]
    r.kv("reference / HRR, power", a["P"] / b["P"], ".1f")
    r.kv("reference / HRR, I-131 inventory", a["A_I"] / b["A_I"], ".1f")
    r.kv("HRR / low, power", b["P"] / rows["low"]["P"], ".1f")
    r.kv("log10 of reference / HRR", math.log10(a["P"] / b["P"]), ".3f")
    r.kv("log10 of HRR / low", math.log10(b["P"] / rows["low"]["P"]), ".3f")
    r.line()
    r.line("same ratio read two ways (base named):")
    r.kv("HRR power as % of reference (base: reference)",
         100 * b["P"] / a["P"], ".2f", "%")
    r.kv("reference power over HRR power (base: HRR)",
         a["P"] / b["P"], ".0f", "x")
    r.save(c.out("l_d_graded"))


if __name__ == "__main__":
    main()
