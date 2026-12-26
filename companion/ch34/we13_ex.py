"""WE 34-13 ... 34-16: the lessons j1-j5 applied to NEW inputs.
Outputs: expected/we13.txt ... we16.txt"""
from __future__ import annotations

import math

import common as c
import l_chain as lc
import l_laminate as ll
import l_maze as lm
import l_roof as lr
import l_suite as ls
from common import Report, m


def we13():
    md = c.r("maze_door")
    r_m = md["r_target_to_mouth_m"]
    base = lm.maze_ratio(md["albedo_per_leg"], md["mouth_area_m2"], r_m, (md["leg1_m"], md["leg2_m"]))
    rep = Report()
    rep.line("WE 34-13: longer maze, legs 4 + 6 m, mouth 1.0 m2, wall to mouth 3 m")
    for al in (0.3, 0.15):
        f = lm.maze_ratio(al, 1.0, r_m, (4.0, 6.0))
        parts = ", ".join(f"{lm.factor(al, 1.0, x):.5f}" for x in (r_m, 4.0, 6.0))
        rep.line(f"alpha {al:4.2f}: factors {parts}")
        rep.line(f"            door / first wall {f:.2e}; lesson maze / this {base / f:.1f}")
    rep.kv("ratio of the two albedos", lm.maze_ratio(0.3, 1.0, 3.0, (4.0, 6.0)) / lm.maze_ratio(0.15, 1.0, 3.0, (4.0, 6.0)), ".2f")
    rep.kv("the same from the lengths alone, (1.2/1.0)^3 (4 6 / 3 4)^2", 1.2 ** 3 * (24 / 12) ** 2, ".2f")
    rep.save("companion/ch34/expected/we13.txt")


def we14():
    fl = c.r("floors")
    d1 = ls.annual_unshielded_mSv(750)
    rep = Report()
    rep.line("WE 34-14: wall at 3.2 m with 15 cm of concrete in place")
    bt = c.P_B * 3.2 ** 2 / d1
    rep.kv("target B", bt, ".4f")
    x_alone = c.mc_x(bt, "Pb") * 10
    pr, bc = ll.product_rule(bt, 15.0)
    cf, _ = ll.lead_for_target(bt, 15.0, "conc_first")
    rep.kv("lead alone, slab MC (mm)", x_alone, ".2f")
    rep.kv("B of 15 cm concrete alone", bc, ".4f")
    rep.kv("product rule (mm)", pr, ".2f")
    rep.kv("concrete first, layered MC (mm)", cf, ".2f")
    rep.kv("product-rule excess (mm)", pr - cf, ".2f")
    rep.save("companion/ch34/expected/we14.txt")


def we15():
    rs = c.r("roof_site")
    rows = lr.ch33_sky()
    s, hrs = 3.0e10, 2000.0
    rep = Report()
    rep.line("WE 34-15: site boundary at 150 m, S = 3e10 /s, 2000 h")
    r = lr.sky_response(150.0, rows)
    rate = s * r * lr.CONV
    ann = rate * hrs / 1000.0
    rep.kv("response per photon at 150 m", r, ".3e")
    rep.kv("rate (uGy/h)", rate, ".3e")
    rep.kv("annual (mSv/a)", ann, ".3e")
    rep.kv("share of P_B", ann / c.P_B, ".3e")
    rep.save("companion/ch34/expected/we15.txt")


def we16():
    rep = Report()
    rep.line("WE 34-16: patient chain with 370 MBq and walk speed 1.2 m/s")
    a0 = 370.0
    tr = c.r("transport")
    up = c.UP
    tu = up["uptake_min"]
    a1 = a0 * m.decay_factor(tu)
    for v in (0.8, 1.2):
        d = m.pass_dose_uSv(c.GAMMA, a1, v, tr["d_corridor_m"], c.FB)
        rep.line(f"speed {v:3.1f} m/s: pass dose {d:.5f} uSv, "
                 f"4500 patients {d * 4500 / 1000:.4f} mSv/a at 1 m")
    up_d = lc.window_dose_uSv(a0, 0, tu, 1.0)
    rep.kv("uptake room per visit at 1 m, 370 MBq (uSv)", up_d, ".3f")
    rep.kv("same, 250 MBq (uSv)", lc.window_dose_uSv(250.0, 0, tu, 1.0), ".3f")
    rep.kv("ratio 370/250", up_d / lc.window_dose_uSv(250.0, 0, tu, 1.0), ".3f")
    rep.save("companion/ch34/expected/we16.txt")


if __name__ == "__main__":
    we13(); we14(); we15(); we16()
