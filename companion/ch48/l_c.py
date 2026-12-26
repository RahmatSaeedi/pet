"""Lessons c: the pool's roles, the configurations, the energy balance.
Outputs: expected/l_c_roles.txt, l_c_config.txt, l_c_balance.txt"""
from __future__ import annotations

import math

import numpy as np
from scipy import optimize

import common as c
from common import m, Report


def roles():
    r = Report()
    rho, cp = c.water(c.T_POOL0, "rho"), c.water(c.T_POOL0, "cp")
    M = rho * c.V_POOL
    Mcp = M * cp
    r.line("The pool as a store: the teaching pool of Chapter 22 (A-421)")
    r.kv("volume, free surface, depth", f"{c.V_POOL:.0f} m3, {c.A_SURF:.0f} m2, {c.DEPTH:.0f} m")
    r.kv("water density at 38 C", rho, ".2f", "kg/m3")
    r.kv("mass of water", M / 1e3, ".1f", "t")
    r.kv("heat capacity M cp", Mcp / 1e6, ".1f", "MJ/K")
    P = c.P_NOM
    r.kv("10 MW over M cp, no removal", P / Mcp * 3600, ".3f", "K/h")
    r.kv("time to heat 1 K at 10 MW", Mcp / P, ".1f", "s")
    # decay heat as the only source: Chapter 22 summation basis (ENDF/B-VIII.0),
    # one full-power cycle, no heat removal at all
    r.line("decay heat as the only source (summation basis, one cycle, no removal):")
    for dT in (20.0, 62.0):
        need = Mcp * dT
        t = optimize.brentq(lambda s: c.decay_energy(s, 1) - need, 1.0, 1e9)
        r.kv(f"  +{dT:.0f} K after", t / 3600, ".1f", "h")
    r.line()
    r.line("The pool as a shield: primary photons through the water above the core")
    z = c.CORE_TOP * 100.0
    E, mu, men = c.photon_table("water")
    r.line(f"water column {c.CORE_TOP:.1f} m = {z:.0f} cm; mu from NIST rows of Chapter 33")
    r.line("E MeV   mu/rho cm2/g   mu z       exp(-mu z)")
    for e in (1.0, 3.0, 6.0):
        k0 = float(np.interp(e, E, mu))
        k = k0 * rho / 1000.0                     # linear coefficient, 1/cm, at the pool density
        r.line(f"{e:4.1f}    {k0:9.5f}   {k*z:8.2f}   {math.exp(-k*z):.3e}")
    r.line("uncollided only: a LOWER bound on what reaches the surface")
    r.line("(the book holds water buildup factors only to 2 MeV)")
    r.save(c.out("l_c_roles"))


def config():
    r = Report()
    rho = c.water(c.T_IN, "rho")
    p_in = c.P_IN_BAR * 1e5
    col = (p_in - m.P_ATM) / (rho * m.G)
    r.line("Pressure at the core inlet: benchmark against the teaching pool")
    r.kv("benchmark inlet pressure", c.P_IN_BAR, ".2f", "bar abs")
    r.kv("water column that gives it", col, ".2f", "m")
    p85 = m.P_ATM + rho * m.G * c.CORE_TOP
    r.kv(f"static pressure at {c.CORE_TOP:.1f} m", p85 / 1e5, ".3f", "bar abs")
    r.kv("difference of the two columns", c.CORE_TOP - col, ".2f", "m")
    r.line()
    r.line("(the force of the flow on one element: l_a_element.txt)")
    r.line()
    lam = c.lam_n16()
    r.line("N-16 left over after the rise from the core to the surface (7.13 s)")
    r.line("route                      speed m/s   time s   exp(-lam t)")
    z = c.CORE_TOP
    for name, w in (("upward jet (assumed)", c.N16T["pool_rise_m_s_upflow_jet"]),
                    ("upward plume (assumed)", c.N16T["pool_rise_m_s_plume"])):
        t = z / w
        r.line(f"{name:26s} {w:7.2f}   {t:7.1f}   {math.exp(-lam*t):.3e}")
    r.line("downward core flow: the water leaves by the pipe, not by the surface")
    r.line()
    kfl = c.data.reg("ch22.nc_path")
    Af, K = float(kfl["A_flapper_m2"]), float(kfl["K_flapper"])
    r.line("Natural-circulation valve (flapper) of Chapter 22 A-423 as a resistor")
    r.line("flow / nominal   Q m3/s   speed m/s   dp Pa")
    for f in (0.01, 0.05, 1.0):
        Q = f * c.Q_TOT
        vv = Q / Af
        r.line(f"{f:12.2f}   {Q:7.4f}   {vv:8.3f}   {K*rho*vv*vv/2:9.1f}")
    r.save(c.out("l_c_config"))


def balance():
    r = Report()
    rho = c.water(c.T_IN, "rho")
    mdot = rho * c.Q_TOT
    cp38 = c.water(c.T_IN, "cp")
    dT0 = m.delta_T(c.P_NOM, mdot, cp38)
    Tm = c.T_IN + dT0 / 2
    cpm = c.water(Tm, "cp")
    dT1 = m.delta_T(c.P_NOM, mdot, cpm)
    r.line("WE 48-1: loop flow and temperature rise from the energy balance")
    r.kv("flow 1000 m3/h as volume", c.Q_TOT, ".5f", "m3/s")
    r.kv("density at 38 C", rho, ".2f", "kg/m3")
    r.kv("mass flow", mdot, ".2f", "kg/s")
    r.kv("cp at 38 C", cp38, ".1f", "J/(kg K)")
    r.kv("rise with cp(38 C)", dT0, ".3f", "K")
    r.kv("mean temperature", Tm, ".2f", "C")
    r.kv("cp at the mean", cpm, ".1f", "J/(kg K)")
    r.kv("rise with cp(mean)", dT1, ".3f", "K")
    r.kv("outlet temperature", c.T_IN + dT1, ".2f", "C")
    # inverse question: flow needed for a chosen rise
    r.line("flow needed for a chosen rise (10 MW, cp at the mean):")
    for dT in (5.0, 8.0, 10.0, 15.0):
        mf = m.mass_flow(c.P_NOM, dT, cpm)
        r.line(f"  rise {dT:5.1f} K -> {mf:7.1f} kg/s = {mf/rho*3600:7.1f} m3/h")
    # the other chapters' rise
    r.kv("Chapter 19 mean channel rise", c.H19_RISE, ".3f", "K")
    r.kv("ratio of the two rises", c.H19_RISE / dT1, ".3f")
    # Ruling: three rises, three flows (flow ladder).  Chapter 32 publishes its channel flow
    # (855.9 m3/h) but no rise; the rise below is what P/(rho Q cp) gives at that flow.
    q32 = 855.9 / 3600.0                       # m3/s, read from the Chapter 32 flow line (l_h._ch32_flow)
    byp = float(c.ch20("bypass_fraction"))
    r.line()
    r.line("three rises, three flows (10 MW, rho 992.97, cp at the mean):")
    r.line("chapter      rise K   flow it implies m3/h   flow / loop flow")
    rows = (("48 loop", dT1), ("19 channels", c.H19_RISE),
            ("32 channels", m.delta_T(c.P_NOM, rho * q32, cpm)))
    for nm, dT in rows:
        mf = m.mass_flow(c.P_NOM, dT, cpm)
        r.line(f"{nm:11s} {dT:8.3f}   {mf/rho*3600:14.1f}   {mf/rho/c.Q_TOT:14.4f}")
    r.kv("rise ratio 19 / 48", c.H19_RISE / dT1, ".4f")
    r.kv("rise ratio 32 / 48", rows[2][1] / dT1, ".4f")
    r.kv("Chapter 20 bypass fraction", byp, ".5f")
    r.kv("bypass alone would give a rise ratio of", 1.0 / (1.0 - byp), ".4f")
    r.kv("points of the 19/48 gap that the bypass explains", (1.0 / (1.0 - byp) - 1) * 100, ".1f")
    r.kv("points of the 19/48 gap, total", (c.H19_RISE / dT1 - 1) * 100, ".1f")
    r.kv("points of the 32/48 gap, total", (rows[2][1] / dT1 - 1) * 100, ".1f")
    r.line()
    # steady pool balance
    T = c.T_POOL0
    Ph = m.hydraulic_power(rho, c.Q_TOT, c.PUMP22["head_m"])
    Ps = Ph / c.PUMP22["efficiency"]
    ua = float(c.POOL["UA_kW_K"]) * 1e3
    loss_wall = ua * (T - c.EVAP["T_air_C"])
    q_ev, p_ev = c.evap_power(T)
    r.line("Pool balance at 38 C (all terms in kW)")
    r.kv("reactor heat into the water", c.P_NOM / 1e3, ".1f", "kW")
    r.kv("pump shaft power ends as heat", Ps / 1e3, ".2f", "kW")
    r.kv("lumped loss UA (T - 25 C)", -loss_wall / 1e3, ".2f", "kW")
    r.kv("evaporation heat", -p_ev / 1e3, ".2f", "kW")
    duty = c.P_NOM + Ps - loss_wall - p_ev
    r.kv("duty left for the exchanger", duty / 1e3, ".1f", "kW")
    r.kv("duty / reactor power", duty / c.P_NOM, ".5f")
    r.line("the Chapter 22 pump is a teaching pump (A-422), 25 m at 1000 m3/h")
    r.save(c.out("l_c_balance"))
    return dict(mdot=mdot, dT=dT1, duty=duty, Ps=Ps)


if __name__ == "__main__":
    roles()
    config()
    balance()
    print("wrote l_c_*.txt")
