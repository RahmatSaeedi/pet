"""WE 34-5 (D): corridor and elevator transport of an injected patient.
Output: expected/we5_transport.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m
import l_hot as lh


def main():
    tr = c.r("transport")
    up = c.UP
    g = c.GAMMA
    rep = Report()
    rep.line("WE 34-5: moving patient, corridor and lift")
    a1 = c.A_FDG * m.decay_factor(up["uptake_min"])
    a2 = c.A_FDG * m.decay_factor(up["uptake_min"] + up["setup_min"] + up["scan_min"])
    v = tr["speed_m_s"]
    rep.kv("A to scanner / back (MBq)", f"{a1:.1f} / {a2:.1f}")
    # [start: hand]
    t_eff = math.pi * tr["d_corridor_m"] / v                # s at distance d
    dose_pass = g * a1 * c.FB * t_eff / 3600.0 / tr["d_corridor_m"] ** 2
    # [end: hand]
    rep.kv("equivalent standing time pi d / v (s)", t_eff, ".3f")
    rep.kv("pass dose to scanner, closed form (uSv)", dose_pass, ".5f")
    num = 0.0
    dt = 0.01
    x = -200.0
    while x < 200.0:
        r2 = tr["d_corridor_m"] ** 2 + (x + dt * v / 2) ** 2
        num += g * a1 * c.FB / r2 * dt / 3600.0
        x += v * dt
    rep.kv("same, numerical sum over +-200 m (uSv)", num, ".5f")
    rep.kv("numerical / closed form", num / dose_pass, ".5f")
    rep.line()
    rep.line("finite corridor: dose share vs length of the walked stretch")
    for half in (1.0, 2.0, 5.0, 10.0, 25.0):
        f = m.pass_dose_finite_uSv(g, a1, v, tr["d_corridor_m"], -half, half, c.FB) / dose_pass
        rep.line(f"half-length {half:5.1f} m: {f:.4f} of the infinite-line dose")
    rep.line()
    d_back = lh.corridor_pass(a2, tr["d_corridor_m"], v, c.FB)
    per_patient = dose_pass + d_back
    n = up["scanners_now"] * up["patients_per_scanner_day"] * up["days_per_year"]
    rep.kv("per patient both ways (uSv)", per_patient, ".5f")
    rep.kv("patients per year", n, ".0f")
    rep.kv("annual dose to a person fixed at 1 m (uSv)", per_patient * n, ".2f")
    rep.line("distance scaling: pass dose ~ 1/d")
    for d in (0.5, 1.0, 2.0, 3.0):
        x1 = lh.corridor_pass(a1, d, v, c.FB)
        rep.line(f"d = {d:3.1f} m: {x1:.5f} uSv per pass")
    rep.line()
    rep.line("lift: the attendant at 0.8 m for the whole ride, no body shield credit")
    el = m.hand_dose_uSv(g, a1 * c.FB, tr["d_elevator_m"], tr["elevator_s"])
    rep.kv("one ride, f_b included (uSv)", el, ".4f")
    el_b = m.hand_dose_uSv(g, a1 * c.FB, 0.5, tr["elevator_s"])
    rep.kv("same at 0.5 m (uSv)", el_b, ".4f")
    rep.kv("ride at 0.8 m / pass at 1 m", el / dose_pass, ".2f")
    rep.save("companion/ch34/expected/we5_transport.txt")


if __name__ == "__main__":
    main()
