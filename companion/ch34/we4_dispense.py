"""WE 34-4 (A): extremity dose at a dispensing station.
Output: expected/we4_dispense.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m
import l_hot as lh


# [start: solve]
def finger_dose_uGy(a_mbq, r_cm, t_s, w_mm, line_l_cm=0.0):
    """Photon kerma to the finger: point or line source, tungsten wall."""
    r = r_cm / 100.0
    geo = 1.0 / r ** 2
    if line_l_cm > 0:
        half = line_l_cm / 2.0
        geo = 2.0 / (line_l_cm / 100.0 * r) * math.atan(half / r_cm)
    return c.GAMMA * a_mbq * lh.w_transm(w_mm) * geo * t_s / 3600.0
# [end: solve]


def main():
    d = c.r("dispensing")
    rep = Report()
    rep.line("WE 34-4: finger photon dose at the dispensing station")
    base = finger_dose_uGy(d["syringe_MBq"], d["finger_distance_cm"], d["handling_s"], 0.0)
    rep.kv("one syringe, point source, no shield (uGy)", base, ".1f")
    line = finger_dose_uGy(d["syringe_MBq"], d["finger_distance_cm"], d["handling_s"], 0.0, 2.5)
    rep.kv("same, 2.5 cm line source (uGy)", line, ".1f")
    rep.kv("line / point", line / base, ".4f")
    n = d["doses_per_day"] * d["days_per_year"]
    rep.kv("syringes per year", n, ".0f")
    rep.line()
    rep.line("distance and time sensitivity, unshielded, per year (mGy)")
    rep.line("r (cm)   t (s)   per syringe (uGy)   per year (mGy)")
    for r_cm, t in ((1.0, 30.0), (2.0, 30.0), (4.0, 30.0), (2.0, 10.0), (2.0, 60.0)):
        x = finger_dose_uGy(d["syringe_MBq"], r_cm, t, 0.0)
        rep.line(f"{r_cm:6.1f} {t:8.0f} {x:18.1f} {x * n / 1000:15.1f}")
    rep.line()
    rep.line("tungsten wall (narrow beam, no buildup), r = 2 cm, t = 30 s")
    for w in (0.0, 1.0, 3.0, 6.0, 12.0):
        x = finger_dose_uGy(d["syringe_MBq"], 2.0, 30.0, w)
        rep.line(f"W {w:5.1f} mm: transmission {lh.w_transm(w):.4f}, "
                 f"{x:8.1f} uGy per syringe, {x * n / 1000:8.1f} mGy/a")
    rep.line()
    rep.line("a remote dispenser changes the distance, not the source:")
    for r_cm in (30.0, 50.0):
        x = finger_dose_uGy(d["syringe_MBq"], r_cm, d["handling_s"], 0.0)
        rep.line(f"r = {r_cm:4.0f} cm: {x:8.3f} uGy per syringe, "
                 f"factor {x / base:.2e} of the 2 cm case")
    rep.save("companion/ch34/expected/we4_dispense.txt")


if __name__ == "__main__":
    main()
