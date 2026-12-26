"""Design studio DS-V, task 3: from a transmission to whole lead sheets by
three curves, then body and third scanner; and the finished cyclotron wall if
the attenuation length is another one (used in task 4).
Output: expected/ds5_barrier.txt"""
from __future__ import annotations

import math

import common as c35  # noqa: F401
import ds5_source as S
from ds5_lib import Report, load, read_kv, val

c34 = S.c34
stack = load(34, "l_stack")
vault = load(34, "l_vault")
SHEET = c34.r("realistic")["rounded_up_lead_mm"]      # mm
AREA_M2 = 24.0                                        # wall 3 m x 8 m (WE 34-12)


# [start: thickness]
def thickness() -> dict:
    """Lead (mm) by three curves, whole sheets, and the dose behind them."""
    w = S.wall(S.source())
    b = w["B"]
    mm = {"archer": c34.archer_x(b, "Pb") * 10, "own": c34.mc_x(b, "Pb") * 10,
          "gate": c34.m.archer_x(b, *c34.gate("Pb")) * 10}
    sheets = {k: math.ceil(v / SHEET - 1e-9) for k, v in mm.items()}
    n = sheets["own"]
    slope = read_kv(34, "l_stack", "mm of lead per unit of ln(dose)")
    down, up = stack.all_rows()
    fac = dict(come=down[0][1], half=down[1][1], dist=down[2][1], body=up[0][1], third=up[1][1])
    over = lambda k: c34.b_of(k * SHEET / 10) / b                      # noqa: E731
    worst = over(n) * fac["body"] * fac["third"]
    return dict(mm=mm, sheets=sheets, n=n, slope=slope, fac=fac, over=over, B=b,
                installed=n * SHEET, by_hand=math.exp(-(n * SHEET - mm["own"]) / slope),
                worst=worst, extra=slope * math.log(worst),
                more=math.ceil(slope * math.log(worst) / SHEET),
                sheet_factor=math.exp(-SHEET / slope),
                sheet_kg=AREA_M2 * SHEET * c34.m.density("Pb"), alone=over(n) * fac["body"])
# [end: thickness]


def cyclotron() -> dict:
    """Dose a year behind the finished 202.9 cm wall if lambda is not 14 cm."""
    t = val(34, "vault.wall_concrete.zone_a")
    return dict(t=t, l15=vault.wrong_lambda(t, 15.0), l168=vault.wrong_lambda(t, 16.8),
                removal=1 / val(33, "removal.concrete.sigma_R.H_0.01wt"),
                goal=c34.P_A)


def main():
    t, v = thickness(), cyclotron()
    r = Report()
    r.line("DS-V task 3: the office wall in lead")
    a, b, g = c34.archer("Pb")
    r.kv("B^-gamma", t["B"] ** -g, ".1f")
    for k in ("archer", "own", "gate"):
        r.kv(f"{k} (mm)", t["mm"][k], ".2f")
        r.kv("  sheets of 1.6 mm", t["sheets"][k], "d")
    for n in (11, 13, 14, 15, 16):
        r.kv(f"dose over goal behind {n} sheets", t["over"](n), ".3f")
    r.kv("mm per unit ln(dose)", t["slope"], ".2f")
    r.kv("14 sheets by hand with that slope", t["by_hand"], ".3f")
    r.kv("one more sheet multiplies the dose by", t["sheet_factor"], ".3f")
    r.kv("body factor at 2.5 m; third scanner", t["fac"]["body"], ".3f")
    r.kv("14 sheets with body", t["alone"], ".3f")
    r.kv("14 sheets with body and third scanner", t["worst"], ".3f")
    r.kv("lead that brings it back to the goal (mm)", t["extra"], ".2f")
    r.kv("  whole sheets", t["more"], "d")
    r.kv("  dose over goal with them", t["over"](t["n"] + t["more"]) * t["fac"]["body"] * t["fac"]["third"], ".3f")
    r.kv("one sheet on 24 m2 (kg)", t["sheet_kg"], ".0f")
    r.line()
    r.line("the finished cyclotron wall, goal 1 mSv/a at lambda = 14 cm")
    r.kv("concrete (cm)", v["t"], ".1f")
    r.kv("lambda 15 cm: dose (mSv/a)", v["l15"] * v["goal"], ".2f")
    r.kv("lambda 16.8 cm: dose (mSv/a)", v["l168"] * v["goal"], ".1f")
    r.kv("1/Sigma_R, 1 % hydrogen (cm)", v["removal"], ".1f")
    r.save("companion/ch35/expected/ds5_barrier.txt")


if __name__ == "__main__":
    main()
