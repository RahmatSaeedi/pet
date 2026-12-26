"""Lesson sec-ch43-d-door: an open door in a pressure cascade (orifice law) and
the dilution time after a contaminating event, with ILLUSTRATIVE air changes
(A-847). Sizing of supply air belongs to Chapter 51. Output: expected/l_d3_door.txt"""
import math
import common as c
from common import Report, m


def main():
    pc = c.m.reg("pressure_cascade")
    r = Report()
    # [start: solve]
    rows = []
    for dp in (5.0, 12.5, 25.0, 50.0):
        v, q = c.m.door_flow(dp)
        rows.append([dp, v, q, q * 3600.0])
    # [end: solve]
    r.table(["dp Pa", "v m/s", "Q m3/s", "Q m3/h"], rows, [".1f", ".2f", ".2f", ".0f"])
    r.line()
    r.kv("door area", pc["door_area_m2"], ".1f", "m2")
    r.kv("Cd", pc["discharge_coefficient"], ".2f")
    r.kv("rho air", pc["air_density_kg_per_m3"], ".2f", "kg/m3")
    r.line()
    ratio = pc["recovery_ratio"]
    r.kv("target reduction ratio", ratio, ".0f")
    rows = [[n, math.log(ratio) / n * 60.0, math.log(2) / n * 60.0, 60.0 / n,
             60.0 / (math.log(ratio) / n * 60.0)] for n in pc["ach_illustration"]]
    r.table(["N 1/h", "t_mix min", "t_half", "t_plug", "openings/h"], rows,
            [".0f", ".1f", ".1f", ".1f", ".1f"])
    r.line("t_mix = ln(ratio)/N: perfectly mixed room, the REFERENCE case.")
    r.line("t_plug = 1/N: ideal one-way (piston) flow; faster by ln(ratio) = %.2f." % math.log(ratio))
    r.line("openings/h = 60/t_mix: a MIXED-room ceiling (plug flow: 60 / t_plug = N).")
    r.line()
    r.line("two-way exchange through an open door, 3 K (Chapter 51, read by name)")
    r.kv("net flow that just stops it", m.published(51, "door.stop_flow_m3_s"), ".3f", "m3/s")
    r.kv("the same flow over the door area", m.published(51, "door.stop_speed_m_s"), ".3f", "m/s")
    r.save(c.OUT + "l_d3_door.txt")


if __name__ == "__main__":
    main()
