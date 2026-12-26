"""Plot data of the Chapter 34 figures (diagrams/data/ch34-*.csv): numbers only.
The transmission curve is written by l_barrier, the routes by l_choice."""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import m, write_csv
import l_vault as lv
import l_stack as st


def main():
    rows = [[mi, float(x), c.archer_b(float(x), mat), m.archer_b(float(x), *c.gate(mat)), math.exp(-m.mu_lin(mat) * x)]
            for mi, mat, xm in ((1, "Pb", 5.0), (2, "concrete", 50.0)) for x in np.linspace(0.0, xm, 81)]
    write_csv("diagrams/data/ch34-archer.csv", ["mat", "x_cm", "B", "gate", "narrow"], rows)
    for mi, mat in ((1, "Pb"), (2, "concrete")):
        x, b, _ = c.curve(mat)
        write_csv(f"diagrams/data/ch34-curve-{mat}.csv", ["x", "mc", "tg", "narrow"],
                  [[a * (10 if mat == "Pb" else 1), v, c.archer_b(a, mat) if a > 0 else 1.0, math.exp(-m.mu_lin(mat) * a)]
                   for a, v in zip(x, b) if a <= (5.0 if mat == "Pb" else 50.0)])
    lam = m.lam_per_min()
    write_csv("diagrams/data/ch34-uptake.csv", ["t", "act", "rt"],
              [[t, math.exp(-lam * t), m.time_avg_factor(t) if t > 0 else 1.0] for t in range(0, 181, 3)])
    hrs = c.r("cyclotron_source")["beam_hours_per_year"]
    lams = (26.3 / math.log(10), 14.0, 16.8)
    write_csv("diagrams/data/ch34-vault.csv", ["t", "low", "mid", "high"],
              [[t] + [lv.rate(float(t), la) * hrs for la in lams] for t in range(0, 301, 5)])
    write_csv("diagrams/data/ch34-corridor.csv", ["ld", "share"],
              [[k / 10.0, 2 / math.pi * math.atan(k / 10.0)] for k in range(0, 101)])
    import l_suite as ls
    d1 = ls.annual_unshielded_mSv(750)
    write_csv("diagrams/data/ch34-goal.csv", ["p", "narrow", "mc"],
              [[p, m.narrow_x(p * 6.25 / d1, "Pb") * 10, c.mc_x(p * 6.25 / d1, "Pb") * 10]
               for p in np.geomspace(0.01, 2.1, 40)])
    down, up = st.all_rows()
    cum, out = 1.0, []
    for i, (_, f) in enumerate(down + up):
        cum *= f
        out.append([i + 1, f, cum])
    write_csv("diagrams/data/ch34-stack.csv", ["i", "f", "cum"], out)
    write_csv("diagrams/data/ch34-waste.csv", ["t", "f18", "cu64"],
              [[t, 1 - math.exp(-t / m.tau_h("F-18")), 1 - math.exp(-t / m.tau_h("Cu-64"))] for t in range(0, 61)])
    print("figure data written")


if __name__ == "__main__":
    main()
