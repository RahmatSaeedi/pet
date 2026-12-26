"""Lessons g: level and make-up, drain-down, siphon and its break, boil-off,
decay-heat removal.  Outputs expected/l_g_*.txt"""
from __future__ import annotations

import math

import numpy as np
from scipy import optimize

import common as c
import l_d
from common import m, Report

RHO = c.water(c.T_IN, "rho")
V, A_S, DEPTH, CORE_TOP = c.V_POOL, c.A_SURF, c.DEPTH, c.CORE_TOP
I = c.INV


def level():
    r = Report()
    r.line("Level and make-up of the teaching pool (24 m2 free surface)")
    r.kv("1 cm of level is", A_S * 0.01, ".3f", "m3")
    r.kv("= share of the 200 m3 inventory", A_S * 0.01 / V, ".4f")
    r.line()
    r.line("evaporation against the water temperature (air 25 C, 50 % RH)")
    r.line("T C   p_sat kPa  flux g/(m2 h)  kg/h   m3/day  mm/day  kW")
    for T in (30.0, 38.0, 45.0, 55.0, 65.0):
        q, P = c.evap_power(T)
        r.line(f"{T:4.0f}  {c.psat(T)/1e3:8.2f}  {c.evap_flux(T)*3.6e6:12.1f}  {q*3600:6.2f}  "
               f"{q*86400/1000:6.3f}  {q*86400/1000/A_S*1000:6.2f}  {P/1e3:6.2f}")
    q, P = c.evap_power(c.T_POOL0)
    r.line()
    r.kv("pool at 38 C: evaporated mass", q * 3600, ".2f", "kg/h")
    r.kv("  per day", q * 86400 / 1000, ".3f", "m3/day")
    r.kv("  level fall per day", q * 86400 / 1000 / A_S * 1000, ".2f", "mm/day")
    r.kv("  heat taken away", P / 1e3, ".2f", "kW")
    r.kv("make-up volume per day (A-947 0.5 m3/h)", I["makeup_m3_h"] * 24, ".1f", "m3/day")
    r.kv("make-up / evaporation", I["makeup_m3_h"] * 24 / (q * 86400 / 1000), ".1f")
    r.line()
    r.line("sensitivity to the room air (the pool stays at 38 C):")
    for T_air, RH in ((25.0, 0.5), (25.0, 0.8), (25.0, 0.2), (35.0, 0.5), (15.0, 0.5)):
        qq = c.evap_flux(c.T_POOL0, T_air, RH) * A_S
        r.line(f"   air {T_air:4.1f} C  RH {RH*100:3.0f} %   {qq*86400/1000:6.3f} m3/day")
    r.line()
    leak, zeta, lo, hi = c.ch46_leak_band()
    r.line("a crack in the wall (Chapter 46 leakage key, cubic law, ITS reference wall:")
    r.line(" head 7 m, wall 1.5 m; not this pool's 10 m, and NOT rescaled here)")
    r.kv("reduction factor zeta read from the key's note (c)", zeta, ".2f")
    r.line("                       zeta 0.01   as published   zeta 1.00")
    r.line(f"leak per metre, L/day/m {lo:9.2f}  {leak:12.2f}  {hi:11.1f}")
    ev = q * 86400
    r.line(f"crack length = evaporation, m {ev/lo:6.1f}  {ev/leak:12.2f}  {ev/hi:11.3f}")
    r.line(f"level fall per metre, mm/day {lo/1000/A_S*1000:7.3f}  {leak/1000/A_S*1000:12.3f}  {hi/1000/A_S*1000:11.2f}")
    r.kv("level change that a 1 mm sensor resolves, in litres", A_S * 1.0, ".1f")
    r.line(f"1 m of crack in {A_S*1.0/lo:7.1f} / {A_S*1.0/leak:6.2f} / {A_S*1.0/hi:6.3f} days gives one 1-mm step")
    r.save(c.out("l_g_level"))
    return dict(q=q, P=P, leak=leak)


def drain():
    r = Report()
    D, K = I["drain_pipe_D_m"], I["drain_K"]
    a = m.area_circle(D)
    r.line("Gravity drain-down through a pipe of 0.20 m, K = 2.5, outlet below the level")
    r.kv("pipe area", a * 1e4, ".1f", "cm2")
    r.kv("pool area / pipe area", A_S / a, ".1f")
    r.line()
    r.line("start head h0   flow m3/s   speed m/s   fall rate mm/s")
    for h in (2.0, 5.0, 8.0, 10.0):
        Q = m.torricelli_flow(a, h, K)
        r.line(f"{h:9.1f}   {Q:9.4f}   {Q/a:8.2f}   {Q/A_S*1000:10.2f}")
    r.line()
    # break at depth zb: outlet centre at depth zb below the NORMAL level; the
    # water leaves while the level is above the outlet and stops when it reaches it.
    r.line("outlet at depth zb below the normal level (the drain stops at the outlet)")
    r.line("zb m   volume lost m3   t to lose 50 %   t to lose 90 %   t to lose 99 %")
    for zb in (2.0, 5.0, 8.0):
        row = []
        for frac in (0.5, 0.9, 0.99):
            h1 = zb * (1 - frac)
            row.append(m.torricelli_time(A_S, a, zb, h1, K) / 60.0)
        r.line(f"{zb:4.1f}   {A_S*zb:10.1f}   {row[0]:11.2f} min  {row[1]:11.2f} min  {row[2]:11.2f} min")
    r.line()
    zb = I["break_depth_m"]
    t_half = m.torricelli_time(A_S, a, zb, zb / 4, K)
    r.kv("zb = 2 m, h0 to h0/4 (level falls 1.5 m)", t_half / 60, ".2f", "min")
    # numerical integration check
    h, t, dt = zb, 0.0, 0.05
    while h > zb / 4:
        h -= dt * m.torricelli_flow(a, h, K) / A_S
        t += dt
    r.kv("Euler 0.05 s, same fall", t / 60, ".2f", "min")
    r.kv("water left above the core top (zb = 2)", CORE_TOP - zb, ".2f", "m")
    r.line()
    r.line("the same outlet, but the pipe is also a siphon (full down to depth zd)")
    r.line("drop height zd below the level   speed m/s   flow m3/s   fall mm/s")
    for zd in (3.0, 6.0, 9.0):
        v = math.sqrt(2 * m.G * zd / (1 + K))
        r.line(f"{zd:20.1f}   {v:9.2f}   {v*a:9.4f}   {v*a/A_S*1000:9.2f}")
    r.save(c.out("l_g_drain"))
    return dict(a=a, t_half=t_half)


def siphon():
    r = Report()
    D, K = I["drain_pipe_D_m"], I["drain_K"]
    a = m.area_circle(D)
    zc = I["siphon_crest_above_surface_m"]
    zd = 6.0                          # outlet below the pool level, m (fictional)
    Kup = 1.0                         # entrance and bend before the crest (fictional)
    v = math.sqrt(2 * m.G * (zd) / (1 + K))
    rho = RHO
    pv = c.psat(c.T_POOL0)
    r.line("A siphon: a line that rises above the pool level to a crest, then falls")
    r.kv("crest above the free surface", zc, ".2f", "m")
    r.kv("outlet below the free surface", zd, ".2f", "m")
    r.kv("full-bore speed sqrt(2 g zd/(1+K))", v, ".3f", "m/s")
    r.kv("flow", v * a, ".4f", "m3/s")
    pc = m.siphon_crest_pressure(m.P_ATM, rho, zc, v, Kup)
    r.kv("crest pressure p_atm - rho g zc - (1+Kup) rho v^2/2", pc / 1e3, ".2f", "kPa")
    r.kv("vapour pressure of the water (38 C)", pv / 1e3, ".2f", "kPa")
    r.kv("crest pressure / p_atm", pc / m.P_ATM, ".4f")
    zmax = m.max_crest_height(m.P_ATM, pv, rho, v, Kup)
    r.kv("highest crest at which p_c = p_v", zmax, ".2f", "m")
    r.kv("same, water at rest (v = 0)", m.max_crest_height(m.P_ATM, pv, rho, 0.0, Kup), ".2f", "m")
    r.line()
    r.line("crest height against crest pressure (v and Kup as above)")
    r.line("zc m   p_c kPa   p_atm - p_c kPa")
    for z in (0.0, 1.0, 3.0, 6.0, 8.0):
        p = m.siphon_crest_pressure(m.P_ATM, rho, z, v, Kup)
        r.line(f"{z:4.1f}   {p/1e3:7.2f}   {(m.P_ATM-p)/1e3:8.2f}")
    r.line()
    # the break: a hole of diameter d at the crest admits air once p_c < p_atm
    d = I["siphon_hole_D_m"]
    ah = m.area_circle(d)
    Ta = c.EVAP["T_air_C"] + 273.15
    Qw = v * a
    mair, choked = m.air_orifice_mass_flow(m.P_ATM, pc, Ta, ah, 0.6)
    Qair = mair * 287.05 * Ta / pc          # volume at the crest pressure
    r.line("K_up before the crest against the highest crest (v as above):")
    for ku in (1.0, 2.0, 3.0):
        r.line(f"   K_up {ku:3.1f}   highest crest {m.max_crest_height(m.P_ATM, pv, rho, v, ku):5.2f} m")
    r.line()
    r.line("an OPEN hole at the crest: air from the room, p_atm, into p_c")
    r.kv("hole diameter, area", f"{d*1e3:.0f} mm, {ah*1e4:.2f} cm2")
    r.kv("pressure ratio p_c / p_atm", pc / m.P_ATM, ".4f")
    r.kv("critical ratio (choking)", (2 / 2.4) ** 3.5, ".4f")
    r.kv("air mass flow, discharge coeff 0.6", mair * 1e3, ".2f", "g/s")
    r.kv("choked?", "yes" if choked else "no")
    r.kv("air volume flow at crest pressure", Qair, ".4f", "m3/s")
    r.kv("water volume flow, full bore", Qw, ".4f", "m3/s")
    r.kv("air / water volume ratio", Qair / Qw, ".3f")
    r.line("hole diameter against that ratio (the question is how much is enough):")
    for dd in (0.006, 0.012, 0.025, 0.050, 0.100):
        mm_, _ = m.air_orifice_mass_flow(m.P_ATM, pc, Ta, m.area_circle(dd), 0.6)
        q = mm_ * 287.05 * Ta / pc
        r.line(f"   {dd*1e3:6.0f} mm   {q:8.4f} m3/s   ratio {q/Qw:7.3f}")
    r.line()
    zi = I["break_depth_m"]
    r.line("what the break decides: how far the level can fall")
    r.kv("siphon inlet submergence zi", zi, ".2f", "m")
    r.kv("no break: level falls to the inlet, volume lost", A_S * zi, ".1f", "m3")
    r.kv("  water left above the core top", CORE_TOP - zi, ".2f", "m")
    r.line("time of that fall: the driving height runs to the OUTER opening")
    r.kv("speed at the end, height 6 - 2 m", math.sqrt(2 * m.G * (zd - zi) / (1 + K)), ".3f", "m/s")
    r.kv("time from 6 m to 4 m", m.torricelli_time(A_S, a, zd, zd - zi, K), ".1f", "s")
    r.kv("wrong: heights 2 m to 0 (inner opening)", m.torricelli_time(A_S, a, zi, 0.0, K), ".1f", "s")
    r.kv("break works at once: water above the core top", CORE_TOP, ".2f", "m")
    r.save(c.out("l_g_siphon"))
    return dict(v=v, pc=pc, zmax=zmax, ratio=Qair / Qw)


def free_area_low():
    """Free water area below 2 m depth (m2): the structures and racks,
    24 x 10 - 200 = 40 m3, are taken as spread evenly over the lower 8 m."""
    return A_S - (A_S * c.DEPTH - V) / (c.DEPTH - 2.0)


def uncover():
    r = Report()
    ncyc = int(c.data.reg("ch22.storage")["cycles_in_core"])
    P0 = c.P_NOM
    zb = I["break_depth_m"]
    V_left = V - A_S * zb
    rho = c.water(c.T_POOL0, "rho")
    cp = c.water(c.T_POOL0, "cp")
    hfg = c.hfg_100()                  # latent heat at 100 C, from the book's NIST rows
    r.line("Boil-off after a loss of level of 2 m (fictional), no cooling at all")
    r.kv("latent heat at 100 C (water22 rows, h_v - h_l)", hfg / 1e6, ".4f", "MJ/kg")
    r.kv("operating history: cycles of Chapter 22", ncyc, ".0f")
    r.kv("water left", V_left, ".1f", "m3")
    r.kv("mass of water left", V_left * rho / 1e3, ".1f", "t")
    dTsat = 100.0 - c.T_POOL0
    E_sens = V_left * rho * cp * dTsat
    r.kv("sensible heat, 38 C to 100 C", E_sens / 1e9, ".2f", "GJ")
    # water to be boiled away until the core top is at the surface.  The structures
    # and racks (24 x 10 - 200 = 40 m3) are taken as spread evenly below 2 m depth, so
    # the free area there is 24 - 5 = 19 m2; mass is conserved while the water warms.
    h_cover = CORE_TOP - zb
    r100 = c.water(100.0, "rho")
    A_low = free_area_low()
    M_below = A_low * (c.DEPTH - CORE_TOP) * r100
    def e_lat(z):
        """J to boil the water above the core top after the level fell by z (z >= 0)."""
        return ((V - (A_S * min(z, 2.0) + A_low * max(z - 2.0, 0.0))) * rho - M_below) * hfg
    V_boil = V_left - A_low * (c.DEPTH - CORE_TOP)
    E_lat = e_lat(zb)
    r.kv("free area beside the structures (below 2 m)", A_low, ".1f", "m2")
    r.kv("water above the core top", V_boil, ".1f", "m3")
    r.kv("mass to boil away", E_lat / hfg / 1e3, ".1f", "t")
    r.kv("latent heat of that water at 100 C", E_lat / 1e9, ".1f", "GJ")
    E_tot = E_sens + E_lat
    r.kv("total energy", E_tot / 1e9, ".1f", "GJ")
    T_END = 1e10                       # 317 years
    E_avail = c.decay_energy(T_END, ncyc)
    r.kv("decay energy of the history in 317 a", E_avail / 1e9, ".1f", "GJ")
    ts = {}
    for nm, E in (("to 100 C", E_sens), ("to uncover", E_tot)):
        if E > E_avail:
            ts[nm] = None
            r.kv(f"time by summation energy, {nm}", "never (E > available)")
            continue
        t = optimize.brentq(lambda s: c.decay_energy(s, ncyc) - E, 1.0, T_END)
        ts[nm] = t
        r.kv(f"time by summation energy, {nm}", t / 86400, ".1f", "d")
    r.line()
    r.line("decay power and the boil-off rate it drives (all heat boils water)")
    r.line("t        P/P0       P kW     boil kg/s   level mm/h")
    for lab, t in (("1 h", 3600.0), ("1 d", 86400.0), ("1 wk", 7 * 86400.0), ("1 mo", 30 * 86400.0)):
        pr = c.decay_ratio(t, ncyc)
        P = pr * P0
        mb = P / hfg
        r.line(f"{lab:5s}  {pr:9.5f}  {P/1e3:8.1f}  {mb:9.4f}  {mb/rho/A_S*1000*3600:9.2f}")
    r.line()
    r.line("sensitivity to the break depth zb (water above the core top = 8.5 - zb):")
    r.line("zb m   cover m   total GJ    time to uncover d")
    for z in (0.5, 2.0, 4.0, 6.0):
        Vl = V - (A_S * min(z, 2.0) + A_low * max(z - 2.0, 0.0))
        El = e_lat(z) + Vl * rho * cp * dTsat
        if El > E_avail:
            r.line(f"{z:4.1f}  {CORE_TOP-z:7.2f}  {El/1e9:9.1f}  {'not in 317 a':>12s}")
            continue
        t = optimize.brentq(lambda s: c.decay_energy(s, ncyc) - El, 1.0, T_END)
        r.line(f"{z:4.1f}  {CORE_TOP-z:7.2f}  {El/1e9:9.1f}  {t/86400:12.1f}")
    r.line()
    # the other extreme: all structures packed at the bottom, no water beside the core
    E2 = E_sens + (V_left * rho) * hfg
    r.kv("total energy if no water stays below the core top", E2 / 1e9, ".1f", "GJ")
    r.kv("margin (available - needed)", (E_avail - E_tot) / 1e9, ".1f", "GJ")
    r.line("(adiabatic; the time bounds BOIL-OFF BY DECAY HEAT only.  Evaporation fed by")
    r.line(" the hall air lowers the level sooner: l_a_three.txt)")
    r.save(c.out("l_g_uncover"))
    return dict(ts=ts, E_tot=E_tot)


def decayhx():
    r = Report()
    P0 = c.P_NOM
    rho = c.water(c.T_IN, "rho")
    cp = c.water(42.3, "cp")
    mdot_nom = rho * c.Q_TOT
    f = c.PONY["fraction_of_nominal_flow_decay_heat_pumps"]
    mdot = f * mdot_nom
    rho_p, cp_p = c.water(c.T_POOL0, "rho"), c.water(c.T_POOL0, "cp")
    Mcp = rho_p * V * cp_p
    G = l_d.pooltemp()["G"]   # lumped exchanger conductance of lesson d-pool (W/K)
    r.line("Decay heat after a trip: what has to be removed, and what a small flow carries")
    r.kv("history", "one cycle of Chapter 22")
    r.kv("nominal mass flow", mdot_nom, ".1f", "kg/s")
    r.kv("pony flow fraction (assumed)", f, ".2f")
    r.line()
    r.line("t       P/P0     P kW   rise full flow   rise 5 % flow  dT/dt   WW/sum-1")
    for lab, t in (("1 s", 1.0), ("10 s", 10.0), ("1 min", 60.0), ("10 min", 600.0), ("1 h", 3600.0),
                   ("1 d", 86400.0), ("1 wk", 7 * 86400.0)):
        pr = c.decay_ratio(t)
        P = pr * P0
        r.line(f"{lab:6s} {pr:7.4f} {P/1e3:7.0f}  {P/(mdot_nom*cp):9.3f} K  {P/(mdot*cp):9.3f} K "
               f"{P/Mcp*3600:6.3f}  {c.ww_ratio(t)/pr-1:+8.3f}")
    r.line()
    r.line("total power (decay heat + delayed-neutron fission, Chapter 22's scram table):")
    r.line("t s   total P/P0  rise full flow  rise 5 % flow  big pump W/W0  rise with it")
    tau = m.tau_from_inertia(float(c.PUMP22["I_rotor_kgm2"]) + float(c.PUMP22["I_flywheel_kgm2"]),
                             2 * math.pi * c.PUMP22["speed_rpm"] / 60.0,
                             m.hydraulic_power(rho, c.Q_TOT, c.PUMP22["head_m"]) / c.PUMP22["efficiency"])
    for t in (4.0, 10.0, 20.0, 60.0):
        x = c.total_ratio(t)
        w = 1.0 / (1.0 + t / tau)
        full = x * P0 / (mdot_nom * cp)
        r.line(f"{t:3.0f}   {x:9.4f}   {full:10.3f} K   {full/f:10.3f} K   {w:12.4f}   {full/w:10.2f} K")
    r.kv("total power falls below 5 % after", optimize.brentq(lambda s: c.total_ratio(s) - 0.05, 1.0, 60.0), ".1f", "s")
    r.line()
    r.kv("pool equilibrium rise P/G at 1 min", c.decay_ratio(60.0) * P0 / G, ".4f", "K")
    r.kv("pool equilibrium rise P/G at 1 h", c.decay_ratio(3600.0) * P0 / G, ".5f", "K")
    # decay heat compared with the heat conducted to ... the exchanger-limited pool
    r.line()
    r.line("time for the decay power to fall below chosen fractions of nominal power:")
    for fr in (0.05, 0.02, 0.01, 0.005, 0.001):
        t = optimize.brentq(lambda s: c.decay_ratio(s) - fr, 0.5, 1e8)
        r.line(f"   {fr*100:6.2f} %   after {t:12.1f} s = {t/3600:9.3f} h")
    r.line()
    r.line("energy the decay heat adds, in units of the pool's M cp K:")
    for lab, t in (("1 h", 3600.0), ("1 d", 86400.0), ("1 wk", 7 * 86400.0)):
        E = c.decay_energy(t)
        r.line(f"   0 to {lab:4s}  {E/1e9:8.2f} GJ  = {E/Mcp:6.3f} K of pool")
    r.save(c.out("l_g_decayhx"))


if __name__ == "__main__":
    level()
    drain()
    siphon()
    uncover()
    decayhx()
    print("wrote l_g_*.txt")
