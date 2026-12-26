"""WE 10-10 (N): loading the trap with targets.

Benchmark trap of the equivalent cylinder (A-181). Targets are represented
as an added, homogenized thermal absorption Delta Sigma_a2 in the whole
trap (A-185). For each loading: k and the reactivity cost in dollars, the
trap-average thermal flux at fixed power relative to the empty trap (flux
depression), and the thermal absorption rate in the target material
Delta Sigma_a2 x phi_th x V (relative to its small-loading limit), which
shows how the production per target atom falls as the load grows.
"""
from __future__ import annotations

from common import data, hrr_solve, model, trap_radius_one_position, water
from homayoun.report import Report


# [start: solve]
def solve():
    rt = trap_radius_one_position()
    beta = data.reg("hrr.beta_eff")
    _, m0 = hrr_solve(rt)
    rows = []
    for d in data.reg("ch10.target_dsa2"):
        trap = model.with_extra_absorption(water(), d, "water+target")
        _, m = hrr_solve(rt, trap=trap)
        dep = m["phi2_trap"] / m0["phi2_trap"]
        rows.append((d, m["k"], model.reactivity(m["k"], m0["k"]) / beta,
                     dep, d * dep))
    d_s, _, _, dep_s, rate_s = rows[1]          # the smallest load
    return rt, [(d, k, rho, dep, dep / dep_s if d > 0 else "-",
                 rate / rate_s) for d, k, rho, dep, rate in rows]
# [end: solve]


def main():
    rt, rows = solve()
    r = Report()
    r.line(f"Benchmark trap (r = {rt:.3f} cm) loaded with a homogenized")
    r.line("thermal absorber dSa2; fixed reactor power")
    r.table(["dSa2 1/cm", "k", "rho $", "phi trap/empty", "per atom",
             "total rate"],
            [list(x) for x in rows],
            [".3f", ".5f", "+.3f", ".4f", ".3f", ".2f"])
    r.line("per atom: absorption per target atom relative to dSa2 = 0.002;")
    r.line("total rate: absorptions in all targets relative to dSa2 = 0.002")
    r.save("companion/ch10/expected/we10_target_load.txt")


if __name__ == "__main__":
    main()
