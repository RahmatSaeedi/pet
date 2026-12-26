"""WE 4-8 (N): growth of the Sr-85 / Sr-82 breakthrough ratio over the life
of a Sr-82/Rb-82 generator, and the dose meaning of a breakthrough ratio.

Sr-85 (64.849 d) decays more slowly than Sr-82 (25.35 d), so the ratio of
the two on the column, and in any breakthrough, grows as
exp((l82 - l85) t). The Rb-82 available per elution falls with Sr-82.
If the column releases a constant fraction of its strontium, the Sr-82 /
Rb-82 ratio in the eluate stays constant while the Sr-85 / Rb-82 ratio
grows. The program also finds the breakthrough ratio at which strontium
would give the patient the same effective dose as the Rb-82 itself.
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model
from homayoun.report import Report, write_csv

L82 = inputs.lam_of("Sr-82", "d")
L85 = inputs.lam_of("Sr-85", "d")


# [start: solve]
def solve():
    r0 = data.reg("gen_sr82.sr85_ratio_cal")
    life = data.reg("gen_sr82.label_expiry_days")
    days = [0, 15, 30, 45, 60]
    rows = []
    for d in days:
        g = float(model.ratio_growth(1.0, L82, L85, d))     # growth factor
        rb = math.exp(-L82 * d)                    # Rb-82 per elution
        rows.append((d, rb, r0 * g, g))
    t_double = model.time_to_ratio(1.0, 2.0, L82, L85)
    # dose: effective dose per MBq of Rb-82 from strontium at a ratio rho
    # (kBq Sr per MBq Rb-82) equals the Rb-82 dose when rho = e_rb / e_sr
    e_rb, e_82, e_85 = data.reg("gen_sr82.dose_coeff_uSv")
    rho_82 = e_rb / e_82
    rho_85 = e_rb / e_85
    return rows, t_double, rho_82, rho_85, life
# [end: solve]


def main():
    rows, t2, rho82, rho85, life = solve()
    r = Report()
    r.kv("lambda Sr-82", L82, ".5f", "1/d")
    r.kv("lambda Sr-85", L85, ".5f", "1/d")
    r.kv("growth rate of the ratio", L82 - L85, ".5f", "1/d")
    r.kv("ratio doubling time", t2, ".1f", "d")
    r.line()
    r.table(["day", "Rb-82 per elution", "Sr-85/Sr-82", "growth factor"],
            [list(x) for x in rows], ["d", ".3f", ".3f", ".3f"])
    r.line("(Rb-82 per elution relative to calibration; Sr-85/Sr-82 activity")
    r.line(" ratio for the teaching value 1.0 at calibration)")
    r.line()
    r.line("Breakthrough ratio at which strontium doubles the patient dose:")
    r.kv("Sr-82, kBq per MBq Rb-82", rho82, ".3f")
    r.kv("Sr-85, kBq per MBq Rb-82", rho85, ".3f")
    r.line()
    r.line("Dose from Sr-85 / dose from Sr-82 in the same eluate:")
    for d, _, ratio, _ in rows:
        r.kv(f"day {d}", ratio * rho82 / rho85, ".3f")
    r.save("companion/ch04/expected/we8_sr85.txt")

    pts = [[d, math.exp(-L82 * d), float(model.ratio_growth(1.0, L82, L85, d))]
           for d in range(0, 61)]
    write_csv("diagrams/data/ch04-sr85.csv", ["d", "rb", "g"], pts)


if __name__ == "__main__":
    main()
