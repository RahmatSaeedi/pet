"""WE 42-7 (A): a tanker accident on a passing road: the distance at which the incident overpressure is 5 kPa, the
length of road inside that distance, and the frequency of an explosion on that length. Frequency and distance only."""
from __future__ import annotations

import math

import common as c
from l_explosion import distance

Report = c.Report
E = c.EXP
KG, ROAD, TRIPS, P_KM, PS = 12500.0, 300.0, 3000.0, 1e-9, 5.0


def main():
    r = Report()
    w = KG * E["h_c_MJ_kg"] * E["yield"] / E["tnt_MJ_kg"]
    d = distance(PS, w)
    half = math.sqrt(d * d - ROAD * ROAD)
    fr = TRIPS * P_KM * 2 * half / 1000
    r.line(f"fuel {KG:.0f} kg: W = {w:.0f} kg, W^(1/3) = {w ** (1 / 3):.2f}")
    r.line(f"on the ground: (2W)^(1/3) = {(2 * w) ** (1 / 3):.2f}; Z for {PS:.0f} kPa = {d / (2 * w) ** (1 / 3):.2f}; distance {d:.0f} m")
    r.line(f"road passes at {ROAD:.0f} m: half length {half:.0f} m, length {2 * half:.0f} m")
    r.line(f"frequency = {TRIPS:.0f} x {P_KM:.0e} per km x {2 * half / 1000:.3f} km = {fr:.2e} per year")
    d2 = distance(PS, 2 * w)
    h2 = math.sqrt(d2 * d2 - ROAD * ROAD)
    r.line(f"full tanker (2 x): distance {d2:.0f} m (x{d2 / d:.3f}), length {2 * h2:.0f} m, frequency x{h2 / half:.2f}")
    c.publish(we7=[w, d, half, fr, d2, h2])
    r.save(c.out("we7"))


if __name__ == "__main__":
    main()
