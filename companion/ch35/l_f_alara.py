"""Lesson sec-ch35-f-alara: continuous optimum of a wall. Writes
diagrams/data/ch35-alara.csv. Output: expected/l_f_alara.txt"""
import math
import common as c
from common import Report, m, data
from homayoun.report import write_csv

MU_PER_MM = 1.0           # teaching attenuation constant (A-682 context)
C_CAPITAL_PER_MM = 36000.0


# [start: solve]
def curve(alpha, s0, mu, c_year, t_mm):
    """Annual total cost X + alpha S at wall thickness t (mm)."""
    return c_year * t_mm + alpha * s0 * math.exp(-mu * t_mm)
# [end: solve]


def main():
    av = data.reg("ch35.alara_value")
    so = data.reg("ch35.shield_options")
    alpha = av["alpha_per_person_Sv"]
    s0 = so["persons"] * so["unshielded_mSv_per_person_a"] / 1000.0   # person-Sv
    cy = C_CAPITAL_PER_MM * m.crf(av["discount_rate"], av["life_years"])
    r = Report()
    r.kv("unshielded collective dose S0 (person-Sv/a)", s0, ".4f")
    r.kv("CRF (5 %, 30 a)", m.crf(av["discount_rate"], av["life_years"]), ".5f")
    r.kv("annual cost per mm (c)", cy, ".1f")
    r.kv("alpha S0 mu (cost per mm at t=0)", alpha * s0 * MU_PER_MM, ".1f")
    t_star = m.optimum_thickness(alpha, s0, MU_PER_MM, cy)
    r.kv("optimum thickness t* (mm)", t_star, ".4f")
    r.kv("transmission at t*", math.exp(-MU_PER_MM * t_star), ".4f")
    cmin = curve(alpha, s0, MU_PER_MM, cy, t_star)
    r.kv("minimum total cost", cmin, ".1f")
    r.kv("  of which protection", cy * t_star, ".1f")
    r.kv("  of which dose cost", alpha * s0 * math.exp(-MU_PER_MM * t_star), ".1f")
    r.kv("S at t* (person-mSv/a)", s0 * math.exp(-MU_PER_MM * t_star) * 1e3, ".2f")
    r.line()
    r.line("how flat is the minimum? thickness range with cost <= 1.05 x min")
    lo = hi = t_star
    step = 0.001
    while curve(alpha, s0, MU_PER_MM, cy, lo - step) <= 1.05 * cmin and lo > step:
        lo -= step
    while curve(alpha, s0, MU_PER_MM, cy, hi + step) <= 1.05 * cmin:
        hi += step
    r.kv("t from (mm)", lo, ".3f")
    r.kv("t to (mm)", hi, ".3f")
    r.line()
    r.line("t* for other alpha (same wall)")
    rows = []
    for a in av["sweep_per_person_Sv"]:
        ts = m.optimum_thickness(a, s0, MU_PER_MM, cy)
        rows.append([a, ts, math.exp(-MU_PER_MM * ts)])
    r.table(["alpha", "t* (mm)", "B(t*)"], rows, [".0e", ".3f", ".4f"])
    r.line()
    r.kv("alpha below which no wall pays (c/(S0 mu))", cy / (s0 * MU_PER_MM), ".1f")
    r.line()
    r.line("near the optimum: error of the wall, extra total cost, dose per person")
    un = so["unshielded_mSv_per_person_a"]
    rows = []
    for e in (-1.0, -0.5, 0.0, 0.5, 1.0):
        rows.append([e, curve(alpha, s0, MU_PER_MM, cy, t_star + e) / cmin - 1.0, un * math.exp(-MU_PER_MM * (t_star + e))])
    r.table(["error (mm)", "extra cost", "mSv/a"], rows, ["+.1f", ".3f", ".2f"])
    r.line()
    b = data.reg("ch35.constraint_budget")
    whole = b["worker_constraint_mSv_per_a"]
    for cons in (whole, whole * b["shares"]["pet_uptake_scanner"]):
        tc = math.log(un / cons) / MU_PER_MM
        cc = curve(alpha, s0, MU_PER_MM, cy, tc)
        r.kv(f"least thickness for {cons:.1f} mSv/a (mm)", tc, ".2f")
        r.kv("  total cost, over the minimum", f"{cc:.0f}  {cc / cmin - 1:.3f}", "")
        r.kv("  alpha at which the optimum alone gives it", cy / (s0 * MU_PER_MM) * math.exp(MU_PER_MM * tc), ".3e")
    pts = [[i * 0.1, curve(alpha, s0, MU_PER_MM, cy, i * 0.1),
            cy * i * 0.1, alpha * s0 * math.exp(-MU_PER_MM * i * 0.1)] for i in range(0, 41)]
    write_csv("diagrams/data/ch35-alara.csv", ["t_mm", "total", "protection", "dose_cost"], pts)
    r.save("companion/ch35/expected/l_f_alara.txt")


if __name__ == "__main__":
    main()
