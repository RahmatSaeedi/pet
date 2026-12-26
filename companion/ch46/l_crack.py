"""Lessons h, h2: bond-slip crack width and cubic-law leakage.
Output: expected/l_crack.txt"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, m


def inputs():
    R = c.REIN
    return (R["bar_diameter_mm"] * 1e-3, R["steel_ratio_eff"], R["bond_stress_MPa"] * 1e6,
            R["E_steel_GPa"] * 1e9)


def run():
    phi, rho_s, tau, Es = inputs()
    Ec, fct = c.E_PA, c.FCT
    n = Es / Ec
    rep = Report()
    rep.line("Lessons h, h2: crack width (bond-slip, constant bond stress) and leakage")
    rep.kv("modular ratio n = Es/Ec", n, ".4f")
    lt = m.transfer_length(phi, fct, rho_s, tau)
    rep.kv("transfer length l_t (mm)", lt * 1e3, ".2f")
    s2 = m.first_crack_steel_stress(fct, rho_s, n)
    rep.kv("steel stress just after cracking (MPa)", s2 / 1e6, ".3f")
    w1 = lt * s2 / Es
    rep.kv("first-crack width l_t sigma/Es (mm)", w1 * 1e3, ".4f")
    rep.kv("same from the general formula (mm)", m.crack_width_max(s2, phi, fct, rho_s, tau, Es, Ec) * 1e3, ".4f")
    rep.line("")
    rep.line("w_max against steel stress (stabilised pattern, spacing 2 l_t)")
    for ss in (100.0, 150.0, 200.0, 250.0, 300.0):
        w = m.crack_width_max(ss * 1e6, phi, fct, rho_s, tau, Es, Ec)
        rep.line(f"  sigma_s {ss:5.0f} MPa: w_max {w * 1e3:7.4f} mm")
    rep.line("")
    rep.line("effect of bar diameter and steel ratio on w at sigma_s = 250 MPa")
    for ph, rr in ((0.016, 0.02), (0.025, 0.02), (0.016, 0.01), (0.016, 0.04)):
        w = m.crack_width_max(250e6, ph, fct, rr, tau, Es, Ec)
        rep.line(f"  phi {ph * 1e3:4.0f} mm, rho {rr:5.3f}: w_max {w * 1e3:7.4f} mm")
    rep.line("")
    rep.line("numerical integral of (eps_s - eps_c) over the spacing 2 l_t")
    for ss in (s2 / 1e6, 250.0):
        xs = np.linspace(0.0, 2.0 * lt, 4001)
        dist = np.minimum(xs, 2.0 * lt - xs)                  # distance to the nearest crack
        sig_s = ss * 1e6 - 4.0 * tau * dist / phi              # steel stress, constant bond
        eps_s = sig_s / Es
        eps_c = 4.0 * tau * rho_s * dist / phi / Ec            # concrete stress = bond force / A_c
        wnum = np.trapezoid(eps_s - eps_c, xs)
        wform = m.crack_width_max(ss * 1e6, phi, fct, rho_s, tau, Es, Ec)
        rep.line(f"  sigma_s {ss:7.3f} MPa: numerical {wnum * 1e3:8.5f} mm, formula {wform * 1e3:8.5f} mm")
    rep.line("")
    total = 1.5
    ncr = total / (w1 * 1e3)
    rep.kv("1.5 mm of opening at the first-crack width: number of cracks", ncr, ".1f")
    rep.kv("flow of ten equal cracks over one, same total opening", 10 * 0.1 ** 3, ".4f")
    rep.line("")
    rep.line("leakage: cubic law, one wall of thickness t at depth h")
    h, t = c.POOL["depth_m"], c.POOL["wall_thickness_m"]
    dp = m.p_hydro(h)
    mu, z = c.LEAK["viscosity_Pa_s"], c.LEAK["reduction_factor"]
    rep.kv("head pressure at the bottom (kPa)", dp / 1e3, ".3f")
    rep.line("w (mm)   q' ideal (m2/s)   q' with reduction   litres/day per m of crack")
    for wmm in c.LEAK["crack_width_mm"]:
        q = m.crack_flow_per_length(wmm * 1e-3, dp, mu, t, 1.0)
        qz = m.crack_flow_per_length(wmm * 1e-3, dp, mu, t, z)
        rep.line(f"{wmm:6.2f}   {q:14.4e}   {qz:14.4e}   {qz * 86400 * 1e3:12.3f}")
    rep.line("")
    q1 = m.crack_flow_per_length(0.1e-3, dp, mu, t, z)
    q2 = m.crack_flow_per_length(0.2e-3, dp, mu, t, z)
    rep.kv("flow ratio, 0.2 mm over 0.1 mm", q2 / q1, ".4f")
    q3 = m.crack_flow_per_length(0.3e-3, dp, mu, t, z)
    rep.kv("flow ratio, 0.3 mm over 0.1 mm", q3 / q1, ".4f")
    # exact widths from the crack-width formula (the lesson-h values 1/7 mm and
    # 0.357143 mm), not their rounded print forms
    for wl in (w1 * 1e3, m.crack_width_max(250e6, phi, fct, rho_s, tau, Es, Ec) * 1e3):
        ql = m.crack_flow_per_length(wl * 1e-3, dp, mu, t, z)
        rep.line(f"  crack width {wl:6.4f} mm (lesson h): {ql * 86400 * 1e3:9.3f} L/day per m")
    rep.line("")
    rep.line("width ladder: L/day per m of crack and crack length for 40 L/day")
    rep.line("  w (mm)   L/day per m   crack length (m)")
    for wmm in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40):
        ql = m.crack_flow_per_length(wmm * 1e-3, dp, mu, t, z) * 86400 * 1e3
        rep.line(f"  {wmm:5.2f}   {ql:11.3f}   {40.0 / ql:13.3f}")
    rep.line("")
    rep.line("vertical crack along the full height h (pressure grows with depth)")
    for wmm in (0.1, 0.2, 0.3):
        Qv = z * (wmm * 1e-3) ** 3 * 1000.0 * m.g_n() * h ** 2 / (24.0 * mu * t)
        rep.line(f"  w {wmm:4.2f} mm: total {Qv * 86400 * 1e3:9.2f} L/day,"
                 f" ratio to the bottom value x h {Qv / (m.crack_flow_per_length(wmm * 1e-3, dp, mu, t, z) * h):6.3f}")
    rep.kv("hydraulic aperture ratio zeta^(1/3) for zeta = 0.05", z ** (1.0 / 3.0), ".4f")
    uw = (0.2e-3) ** 2 * dp / (12 * mu * t)
    rep.kv("Reynolds number, hydraulic diameter 2w, w = 0.2 mm", 1000.0 * uw * 4e-4 / mu, ".2f")
    area = 2.0 * c.POOL["half_length_m"] * c.POOL["width_m"]
    rep.line("crack length L_c giving one 1-mm level step in 24 h (w = 0.2 mm):")
    dv = area * 1e-3
    qz = m.crack_flow_per_length(0.2e-3, dp, mu, t, z)
    rep.kv("  L_c = volume per day / (q' x 86400) (m)", dv / (qz * 86400), ".3f")
    rep.line("flow velocity in the crack, mean, w = 0.2 mm, ideal (mm/s):")
    rep.kv("  u = w^2 dp /(12 mu t)", (0.2e-3) ** 2 * dp / (12 * mu * t) * 1e3, ".3f")
    rep.save("companion/ch46/expected/l_crack.txt")


if __name__ == "__main__":
    run()
