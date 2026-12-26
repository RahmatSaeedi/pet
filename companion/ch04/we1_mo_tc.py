"""WE 4-1 (A): Mo-99/Tc-99m time of maximum daughter activity, with
branching (eq-ch04-tmax, eq-ch04-a2-at-tmax, eq-ch04-transient-ratio).

The column is assumed freshly eluted at t = 0. Case 1: complete elution
(pure parent). Case 2: the teaching elution efficiency leaves a residual.
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model
from homayoun.report import Report, write_csv

L1 = inputs.lam_of("Mo-99", "h")
L2 = inputs.lam_of("Tc-99m", "h")


# [start: solve]
def solve():
    b_tot = inputs.b_mo_tc()                       # WE 4-6, about 0.876
    mo = data.nuclear()["nuclides"]["Mo-99"]
    b_dir = mo["feed_Tc-99m_direct_pct"]["value"] / 100
    t_max = model.t_max_daughter(L1, L2)           # does not depend on b
    rows = []
    for name, b in (("no branching", 1.0), ("direct beta only", b_dir),
                    ("total feeding", b_tot)):
        a2max = model.a2_at_tmax(1.0, L1, L2, b)   # per unit Mo-99 at t=0
        ratio = model.equilibrium_ratio(L1, L2, b)
        rows.append((name, b, a2max, ratio))
    # flatness of the maximum: an elution 24 h after the last one
    a24 = model.daughter_activity(1.0, L1, L2, 24.0, b=b_tot)
    a2max = model.a2_at_tmax(1.0, L1, L2, b_tot)
    t95 = model.time_to_fraction(L1, L2, 0.95)
    t99 = model.time_to_fraction(L1, L2, 0.99)
    return b_tot, b_dir, t_max, rows, a24 / a2max, t95, t99
# [end: solve]


def tmax_with_residual(eta: float, b: float, t_prev: float = 24.0) -> tuple:
    """Daughter maximum after an elution that left (1-eta) of the column
    (the previous elution was t_prev earlier, starting from a clean column)."""
    a2_before = model.daughter_activity(1.0, L1, L2, t_prev, b=b)
    a1 = math.exp(-L1 * t_prev)
    res = (1 - eta) * a2_before
    ts = [k * 0.01 for k in range(0, 6001)]
    vals = [model.ingrowth_after_elution(a1, res, L1, L2, t, b) for t in ts]
    k = max(range(len(ts)), key=lambda i: vals[i])
    t_cf = model.t_max_residual(L1, L2, b, a1, res)   # closed form, L6
    return ts[k], vals[k] / a1, res / a1, t_cf


def main():
    b_tot, b_dir, t_max, rows, flat, t95, t99 = solve()
    eta = data.reg("gen_mo99.eta_el")
    r = Report()
    r.line("Mo-99 -> Tc-99m, column eluted at t = 0 (activities per unit")
    r.line("Mo-99 activity at t = 0)")
    r.line()
    r.kv("lambda_1 (Mo-99)", L1, ".6f", "1/h")
    r.kv("lambda_2 (Tc-99m)", L2, ".6f", "1/h")
    r.kv("t_max = ln(l2/l1)/(l2 - l1)", t_max, ".2f", "h")
    r.kv("Mo-99 left at t_max, A1/A1(0)", math.exp(-L1 * t_max), ".4f")
    r.line()
    r.table(["branching case", "b", "A2(t_max)", "A2/A1 at eq."],
            [[n, b, a, q] for n, b, a, q in rows], ["s", ".4f", ".4f", ".4f"])
    r.line()
    r.kv("A2(24 h) / A2(t_max), b total", flat, ".4f")
    r.kv("time to 95 % of equilibrium", t95, ".1f", "h")
    r.kv("time to 99 % of equilibrium", t99, ".1f", "h")
    r.line()
    t_r, a_r, res, t_cf = tmax_with_residual(eta, b_tot)
    r.line(f"With a residual: elution efficiency {eta:.2f}, previous elution")
    r.line("24 h earlier (activities per unit Mo-99 at this elution)")
    r.kv("residual Tc-99m left on the column", res, ".4f")
    r.kv("t_max after this elution (grid)", t_r, ".2f", "h")
    r.kv("t_max, closed form (eq-ch04-tmax-res)", t_cf, ".2f", "h")
    r.kv("A2 at that maximum", a_r, ".4f")
    r.save("companion/ch04/expected/we1_mo_tc.txt")

    # figure: one week of daily elutions at 08:00 (t = 0 is a clean column)
    el = [24.0 * k for k in range(1, 7)]
    eluted, grid = model.simulate_column(1.0, 0.0, L1, L2, el, eta, 168.0,
                                         b=b_tot, n_grid=672)
    write_csv("diagrams/data/ch04-mo-tc.csv", ["t", "A1", "A2"],
              [[t, a1, a2] for t, a1, a2 in grid])
    write_csv("diagrams/data/ch04-mo-tc-eluted.csv", ["t", "E"],
              [[t, e] for t, e in eluted])


if __name__ == "__main__":
    main()
