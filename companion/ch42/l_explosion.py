"""Lesson g-blast: an accident of a fuel tanker on the road: cube-root scaling and the incident
overpressure against distance. The curve is the Kinney-Graham relation as printed in
arXiv:2408.04078, Eq. (5) (the 1985 book itself was not opened, U-413), a relation for a burst in free air.
The accident is on the ground: the energy fills half a sphere, so the mass is doubled first (ideal rigid
ground, register `ground_factor`). Frequency and distance only."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m
from homayoun.report import write_csv

Report = c.Report
E = c.EXP
P0 = 101.325  # kPa, standard atmosphere


# [start: blast]
def overpressure_kpa(r_m, w_kg, ground=2.0):
    """Hopkinson-Cranz: Ps depends on Z = R / (ground W)^(1/3).

    ground = 2 on the ground, 1 in free air."""
    z = r_m / (ground * w_kg) ** (1.0 / 3.0)
    return P0 * float(m.kg_overpressure_ratio(z))
# [end: blast]


def distance(p_kpa, w_kg):
    """Distance at which a burst on the ground gives the overpressure p_kpa [m]."""
    return m.distance_for_overpressure(p_kpa / P0, E["ground_factor"] * w_kg)


def road_rate(p_kpa, w_kg, trips, p_km, road_m):
    """Yearly frequency of an accident whose overpressure at the site is above p_kpa: the length of a
    straight road nearer than distance(p) times trips and frequency per km."""
    d = distance(p_kpa, w_kg)
    if d <= road_m:
        return 0.0, d, 0.0
    length = 2.0 * math.sqrt(d * d - road_m * road_m)
    return trips * p_km * length / 1000.0, d, length


def main():
    r = Report()
    assert E["ground_factor"] == 2.0
    w = E["truck_kg"] * E["h_c_MJ_kg"] * E["yield"] / E["tnt_MJ_kg"]
    r.line(f"fuel {E['truck_kg']:.0f} kg x {E['h_c_MJ_kg']} MJ/kg x yield {E['yield']} / {E['tnt_MJ_kg']} MJ/kg TNT")
    r.line(f"TNT equivalent W = {w:.0f} kg; W^(1/3) = {w ** (1 / 3):.3f} kg^(1/3)")
    r.line()
    r.line("scaling check: same Z, different charge => same pressure")
    rows = []
    for ww in (1000.0, 8000.0, 64000.0):
        rr = 10.0 * ww ** (1 / 3)
        rows.append([ww, rr, rr / (2 * ww) ** (1 / 3), overpressure_kpa(rr, ww)])
    r.table(["W [kg]", "R [m]", "Z", "Ps [kPa]"], rows, [".0f", ".1f", ".3f", ".4f"])
    r.line()
    r.line("overpressure against distance for this charge")
    rows = []
    for rr in (50.0, 100.0, 200.0, 300.0, E["dist_m"], 600.0, 800.0, 1000.0):
        z = rr / (2 * w) ** (1 / 3)
        rows.append([rr, z, overpressure_kpa(rr, w), overpressure_kpa(rr, w, 1.0)])
    r.table(["R [m]", "Z [m/kg^1/3]", "Ps [kPa]", "in free air"], rows, [".0f", ".3f", ".3f", ".3f"])
    ps_site = overpressure_kpa(E["dist_m"], w)
    r.line()
    r.line("stand-off distance for given incident overpressure")
    rows = []
    for p in E["p_ps_kpa"]:
        d = distance(p, w)
        rows.append([p, d, d / (2 * w) ** (1 / 3), m.distance_for_overpressure(p / P0, w)])
    r.table(["Ps [kPa]", "R [m]", "Z", "R in free air"], rows, [".1f", ".1f", ".3f", ".1f"])
    r.line()
    r.line("hazard curve: yearly frequency of an accident with more than p at the site")
    rows, pub = [], []
    for p in (3.0, 5.0, 7.0, 9.0):
        fr, d, ln = road_rate(p, w, E["trips"], E["p_km"], E["dist_m"])
        rows.append([p, d, ln, fr])
        pub.append([p, d, ln, fr])
    r.table(["p [kPa]", "d [m]", "road inside d [m]", "freq [1/a]"], rows, [".0f", ".0f", ".0f", ".2e"])
    r.line()
    W4 = 4 * w
    r.line(f"four times the charge: distance for the same pressure x {4 ** (1 / 3):.4f}")
    c.publish(ex_W=w, ex_ps_site=ps_site, ex_ps_air=overpressure_kpa(E["dist_m"], w, 1.0), ex_curve=pub, ex_Z_site=E["dist_m"] / (2 * w) ** (1 / 3), ex_ps4=overpressure_kpa(E["dist_m"], W4),
              ex_d=[distance(p, w) for p in E["p_ps_kpa"]],
              ex_freq=road_rate(5.0, w, E["trips"], E["p_km"], E["dist_m"])[0])
    write_csv(c.csv("blast"), ["R", "Ps_kPa"], [[x, overpressure_kpa(x, w)] for x in np.logspace(1.3, 3.2, 40)])
    r.save(c.out("l_explosion"))


if __name__ == "__main__":
    main()
