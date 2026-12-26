"""WE 4-7 (M): the ingrowth model against a published regrowth table.

A US label of a Mo-99/Tc-99m generator prints a table "Approximate Yield
(% of First Elution)", 1 to 6 h after the first elution (tag b;
data/register.d/ch04.yml). Elsewhere the same label says that about 47 % of
the MAXIMUM AVAILABLE Tc-99m is reached after 6 h. The model tests which of
the two sentences the table obeys: a first elution at t = 0 from a column in
transient equilibrium; then
  (a) A2(t) / A2_eq(t) = 1 - exp(-(l2 - l1) t)        (equilibrium-relative)
  (b) A2(t) / A2(0-)                                    (first-elution-relative)
and the effect of an incomplete first elution (teaching efficiency).
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model
from homayoun.report import Report

L1 = inputs.lam_of("Mo-99", "h")
L2 = inputs.lam_of("Tc-99m", "h")


# [start: solve]
def solve():
    table = data.reg("gen_mo99.label_regrowth_pct")
    b = inputs.b_mo_tc()
    k_eq = model.equilibrium_ratio(L1, L2, b)
    eta = data.reg("gen_mo99.eta_el")
    a2_first = k_eq * 1.0             # column at equilibrium, A1(0) = 1
    rows = []
    for t, lab in table:
        f_eq = float(model.approach_fraction(L1, L2, t))
        a2 = model.daughter_activity(1.0, L1, L2, t, b=b)          # complete
        a2_res = model.ingrowth_after_elution(1.0, (1 - eta) * a2_first,
                                              L1, L2, t, b)         # residual
        rows.append((t, lab, 100 * f_eq, 100 * a2 / a2_first,
                     100 * eta * a2_res / (eta * a2_first)))
    rms_a = math.sqrt(sum((x[2] - x[1]) ** 2 for x in rows) / len(rows))
    rms_b = math.sqrt(sum((x[3] - x[1]) ** 2 for x in rows) / len(rows))
    return rows, (rms_a, rms_b), eta
# [end: solve]


def main():
    rows, rms, eta = solve()
    r = Report()
    r.line("Second-elution yield, % of the first elution")
    r.line()
    r.table(["t h", "label", "model (a)", "model (b)", f"(b), eta {eta:.2f}"],
            [list(x) for x in rows], [".0f", ".0f", ".1f", ".1f", ".1f"])
    r.line()
    r.kv("rms difference, model (a) - label", rms[0], ".2f", "points")
    r.kv("rms difference, model (b) - label", rms[1], ".2f", "points")
    r.line("(a) relative to the equilibrium amount at time t; (b) relative to")
    r.line("the first elution, complete; last column: the first elution left")
    r.line("a residual of (1 - eta) on the column.")
    last = rows[-1]
    r.line()
    r.line("First elution 20 GBq; second elution 6 h later, GBq")
    r.kv("label figure read as % of the first", 0.20 * last[1], ".1f")
    r.kv("model, first elution complete", 0.20 * last[3], ".1f")
    r.kv(f"model, every elution takes {100 * eta:.0f} %", 0.20 * last[4], ".1f")
    r.save("companion/ch04/expected/we7_label.txt")


if __name__ == "__main__":
    main()
