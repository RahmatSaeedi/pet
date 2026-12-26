"""WE 34-12 (E): mass and load of the barrier: lead sheet, concrete, tungsten.
Output: expected/we12_mass.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m
import l_suite as ls

SHEET_MM = 1.6          # teaching sheet quantum (as in the stack lesson)
G = 9.80665


def main():
    b = c.P_B * 2.5 ** 2 / ls.annual_unshielded_mSv(750)
    x_pb = c.mc_x(b, "Pb")                # cm
    x_cn = c.mc_x(b, "concrete")
    rho_pb, rho_cn = m.density("Pb"), m.density("concrete")
    rep = Report()
    rep.line("WE 34-12: what the barrier weighs (B = 0.0465, slab MC curve)")
    rep.kv("Pb thickness (mm)", x_pb * 10, ".2f")
    rep.kv("concrete thickness (cm)", x_cn, ".2f")
    m_pb = rho_pb * x_pb * 10.0          # kg per m2: g/cm3 * cm * 10
    m_cn = rho_cn * x_cn * 10.0
    rep.kv("Pb surface mass (kg/m2)", m_pb, ".1f")
    rep.kv("concrete surface mass (kg/m2)", m_cn, ".1f")
    rep.kv("ratio concrete / lead mass", m_cn / m_pb, ".2f")
    rep.kv("Pb load (kPa)", m_pb * G / 1000.0, ".3f")
    rep.kv("concrete load (kPa)", m_cn * G / 1000.0, ".3f")
    n = math.ceil(x_pb * 10 / SHEET_MM)
    rep.kv("whole 1.6 mm sheets", n, ".0f")
    rep.kv("installed Pb (mm)", n * SHEET_MM, ".1f")
    rep.kv("margin from rounding up (mm)", n * SHEET_MM - x_pb * 10, ".2f")
    rep.kv("dose with the whole sheets / goal", c.b_of(n * SHEET_MM / 10) / b, ".3f")
    area = 3.0 * 8.0
    rep.kv("wall 3 m x 8 m: Pb mass (kg)", m_pb * area, ".0f")
    rep.kv("wall 3 m x 8 m: concrete mass (kg)", m_cn * area, ".0f")
    rep.save("companion/ch34/expected/we12_mass.txt")


if __name__ == "__main__":
    main()
