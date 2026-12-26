"""WE 10-5 (N/E): flux-trap size against peak thermal flux against
reactivity cost.

Equivalent cylinder (A-181) with the fuel area kept (the trap pushes the
fuel outward). For each trap radius (A-183): k, reactivity relative to the
core without a trap (in dollars, beta_eff of the register), thermal flux
at the centre and averaged over the trap at FIXED POWER (relative to the
fuel-average thermal flux of the benchmark trap, and anchored to ANL's
core average, D-101), an irradiation-capacity index (trap-average flux x
trap area) and the radial power peaking. The radius of the largest centre
flux is refined with a bounded search. The decision step: Pareto set of
the four criteria, then a teaching reactivity budget (A-187).
"""
from __future__ import annotations

from scipy.optimize import minimize_scalar

from common import data, hrr_solve, model, trap_radius_one_position
from homayoun.report import Report, write_csv

CRIT = (("centre", 1), ("cap", 1), ("rho", 1), ("peak", -1))   # +1: larger is better


def dominated(x, others):
    for y in others:
        if y is x:
            continue
        ge = all(s * y[c] >= s * x[c] for c, s in CRIT)
        gt = any(s * y[c] > s * x[c] for c, s in CRIT)
        if ge and gt:
            return True
    return False


# [start: solve]
def solve():
    beta = data.reg("hrr.beta_eff")
    rt0 = trap_radius_one_position()
    _, m_none = hrr_solve(0.0)
    _, m_base = hrr_solve(rt0)
    ref = m_base["phi2_fuel"]           # per unit power
    anchor = data.reg("hrr_anl.flux_leu_bol")[3]
    rows = []
    for rt in data.reg("ch10.trap_radius_cm"):
        _, m = hrr_solve(rt)
        rho = model.reactivity(m["k"], m_none["k"]) / beta
        cap = m["phi2_trap"] / ref * (rt / rt0) ** 2
        rows.append(dict(rt=rt, k=m["k"], rho=rho,
                         centre=m["phi2_centre"] / ref,
                         trap=m["phi2_trap"] / ref, cap=cap, peak=m["peaking"],
                         abs_c=m["phi2_centre"] / ref * anchor))
    best = minimize_scalar(lambda r: -hrr_solve(r)[1]["phi2_centre"],
                           bounds=(3.0, 9.0), method="bounded",
                           options={"xatol": 1e-3})
    r_best = float(best.x)
    c_best = hrr_solve(r_best)[1]["phi2_centre"] / ref
    for x in rows:
        x["pareto"] = not dominated(x, rows)
    budget = data.reg("ch10.trap_rho_budget_dollar")
    ok = [x for x in rows if x["rho"] >= -budget and x["rt"] > 0]
    pick_c = max(ok, key=lambda x: x["centre"])
    pick_v = max(ok, key=lambda x: x["cap"])
    picks = []
    for f in (0.5, 1.0, 2.0):
        okf = [x for x in rows if x["rho"] >= -f * budget and x["rt"] > 0]
        picks.append((f * budget, max(okf, key=lambda x: x["centre"])["rt"],
                      max(okf, key=lambda x: x["cap"])["rt"]))
    return rows, r_best, c_best, budget, pick_c, pick_v, picks
# [end: solve]


def main():
    rows, r_best, c_best, budget, pick_c, pick_v, picks = solve()
    r = Report()
    r.line("Trap radius sweep, fuel area kept; fluxes at fixed power,")
    r.line("relative to the fuel-average phi2 with the benchmark trap")
    r.table(["r_t cm", "k", "rho $", "centre", "trap avg", "capacity",
             "peaking", "Pareto"],
            [[x["rt"], x["k"], x["rho"], x["centre"], x["trap"], x["cap"],
              x["peak"], "yes" if x["pareto"] else "no"] for x in rows],
            [".3f", ".5f", "+.2f", ".3f", ".3f", ".2f", ".3f", "s"])
    r.line("rho: relative to the core without a trap; beta_eff 0.007275")
    r.line()
    r.table(["r_t cm", "centre phi2 n/cm2/s (anchored, axial avg)"],
            [[x["rt"], f"{x['abs_c']:.3e}"] for x in rows if x["rt"] > 0],
            [".3f", "s"])
    r.line()
    r.kv("radius of the largest centre flux", r_best, ".2f", "cm")
    r.kv("  centre flux there (relative)", c_best, ".3f")
    r.kv("teaching reactivity budget", budget, ".1f", "$")
    r.kv("  within it, best centre flux at", pick_c["rt"], ".3f", "cm")
    r.kv("  within it, best capacity at", pick_v["rt"], ".3f", "cm")
    r.line()
    r.table(["budget $", "best centre r_t cm", "best capacity r_t cm"],
            [list(p) for p in picks], [".1f", ".3f", ".3f"])
    r.save("companion/ch10/expected/we5_trade.txt")
    write_csv("diagrams/data/ch10-trap-trade.csv",
              ["rt", "centre", "trap", "rho", "peak"],
              [[x["rt"], x["centre"], x["trap"], x["rho"], x["peak"]]
               for x in rows])


if __name__ == "__main__":
    main()
