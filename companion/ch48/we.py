r"""Six worked examples of Chapter 48: one 5 MW teaching loop, sized step by step.

The loop is not the campus loop of the lessons (10 MW); every input is stated in the
example text.  Each function writes expected/weN.txt.  No result is a design value."""
from __future__ import annotations

import math

import common as c
from common import m, Report

G = m.G
IN = dict(P=5.0e6, rise=8.0, T_in=35.0, D=0.25,                      # WE 1
          Tc_in=27.0, Qc=600.0, U=7000.0, plate=0.50,                 # WE 2
          H0=20.0, H_half=18.0, loss=11.0, eta=0.75, z=6.0, hs=3.0, need=3.0,   # WE 3
          rpm=1480.0, I_rotor=1.0, tau=12.0, tR=0.25,                 # WE 4
          factor=200.0, cells=4, short=0.02,                          # WE 5
          T_layer=50.0, h=1.2, U_ret=0.06, A=16.0, dz=0.2)    # WE 6


def we1():
    r = Report(); r.line("WE 48-1: flow and pipe speed from the energy balance")
    cp = c.water(IN["T_in"] + IN["rise"] / 2, "cp"); rho = c.water(IN["T_in"], "rho")
    W = m.mass_flow(IN["P"], IN["rise"], cp); Q = W / rho
    v = Q / m.area_circle(IN["D"])
    r.kv("cp at 39 C, rho at 35 C", f"{cp:.0f} J/(kg K), {rho:.1f} kg/m3")
    r.kv("mass flow", W, ".2f", "kg/s"); r.kv("volume flow", Q * 3600, ".1f", "m3/h")
    r.kv("pipe speed, D 0.25 m", v, ".2f", "m/s"); r.kv("dynamic head", v * v / 2 / G, ".3f", "m")
    r.save(c.out("we1"))
    return dict(W=W, Q=Q, cp=cp, rho=rho, v=v)


def we2():
    a = we1(); r = Report(); r.line("WE 48-2: exchanger area and plate count")
    Ch = a["W"] * a["cp"]; Tc = IN["Tc_in"]
    Cc = c.water(Tc, "rho") * IN["Qc"] / 3600 * c.water(Tc, "cp")
    Tco = Tc + IN["P"] / Cc; Th = IN["T_in"] + IN["rise"]
    L = m.lmtd_counter(Th, IN["T_in"], Tc, Tco); UA = IN["P"] / L; A = UA / IN["U"]; n = math.ceil(A / IN["plate"])
    r.kv("secondary capacity rate", Cc / 1e6, ".4f", "MW/K"); r.kv("primary capacity rate", Ch / 1e6, ".4f", "MW/K")
    r.kv("secondary outlet", Tco, ".2f", "C")
    r.kv("differences at the two ends", f"{Th - Tco:.2f} and {IN['T_in'] - Tc:.2f} K")
    r.kv("LMTD", L, ".3f", "K"); r.kv("UA", UA / 1e6, ".4f", "MW/K"); r.kv("area", A, ".1f", "m2"); r.kv("plates", n, "d")
    eps = IN["P"] / (min(Ch, Cc) * (Th - Tc)); NTU = UA / min(Ch, Cc); Cr = min(Ch, Cc) / max(Ch, Cc)
    r.kv("check: eps = q/q_max", eps, ".4f"); r.kv("check: eps(NTU, Cr)", m.eff_counter(NTU, Cr), ".4f")
    U2 = 1 / (1 / IN["U"] + 2e-5); r.kv("U with 2e-5 m2K/W more fouling", U2, ".0f")
    r.kv("plates then", math.ceil(UA / U2 / IN["plate"]), "d")
    r.save(c.out("we2"))
    return dict(UA=UA, n=n)


def we3():
    a = we1(); r = Report(); r.line("WE 48-3: working point, two ways to the wanted flow, NPSH")
    q = a["Q"]; aa = (IN["H0"] - IN["H_half"]) / (0.5 * q) ** 2; K = IN["loss"] / q ** 2
    Qo, Ho = m.operating_point(IN["H0"], aa, 0.0, K)
    r.kv("pump a, loop K (m per (m3/s)^2)", f"{aa:.1f}, {K:.1f}")
    r.kv("pump head at the wanted flow", IN["H0"] - aa * q * q, ".2f", "m")
    r.kv("working point", f"{Qo * 3600:.1f} m3/h = {Qo / q:.4f} of wanted, {Ho:.2f} m")
    r.kv("head for a throttle at the wanted flow", IN["H0"] - aa * q * q - IN["loss"], ".2f", "m")
    P1 = m.hydraulic_power(a["rho"], q, IN["H0"] - aa * q * q) / IN["eta"]
    n = math.sqrt((IN["loss"] + aa * q * q) / IN["H0"]); P2 = m.hydraulic_power(a["rho"], q, IN["loss"]) / IN["eta"]
    r.kv("shaft power, throttled", P1 / 1e3, ".2f", "kW"); r.kv("speed ratio, valve open", n, ".4f"); r.kv("shaft power, by speed", P2 / 1e3, ".2f", "kW")
    for T in (43.0, 60.0):
        rho, pv = c.water(T, "rho"), c.psat(T)
        r.kv(f"{T:.0f} C: p_v, NPSHa", f"{pv / 1e3:.2f} kPa, {m.npsh_available(m.P_ATM, rho, IN['z'], pv, IN['hs']):.2f} m")
    r.save(c.out("we3"))
    return dict(P1=P1)


def we4():
    b = we3(); r = Report(); r.line("WE 48-4: flywheel for a chosen time constant")
    om = 2 * math.pi * IN["rpm"] / 60; I = m.inertia_for_tau(IN["tau"], om, b["P1"]); If = I - IN["I_rotor"]
    R = m.disc_radius_for_inertia(If, 7850.0, IN["tR"]); M = 7850 * math.pi * R ** 3 * IN["tR"]
    r.kv("omega, shaft power", f"{om:.2f} rad/s, {b['P1'] / 1e3:.2f} kW"); r.kv("total inertia, flywheel", f"{I:.2f}, {If:.2f} kg m2")
    r.kv("R, thickness, mass", f"{R:.3f} m, {R * IN['tR'] * 100:.1f} cm, {M:.0f} kg"); r.kv("rim speed", om * R, ".1f", "m/s")
    r.kv("flow after 30 s", 1 / (1 + 30 / IN["tau"]), ".3f"); r.kv("energy", 0.5 * I * om * om / 1e3, ".1f", "kJ")
    r.save(c.out("we4"))


def we5():
    a = we1(); r = Report(); r.line("WE 48-5: delay tank for a factor of 200")
    lam = c.lam_n16(); f = IN["factor"]; n = IN["cells"]
    for lab, t in (("plug", math.log(f) / lam), ("one mixed", (f - 1) / lam), ("4 cells", n * (f ** (1 / n) - 1) / lam)):
        r.kv(lab, f"{t:8.1f} s   {a['Q'] * t:8.2f} m3")
    t = n * (f ** (1 / n) - 1) / lam
    r.kv("2 % short cut past the 4 cells", IN["short"] + (1 - IN["short"]) / f, ".4f")
    r.kv("   = one part in", 1 / (IN["short"] + (1 - IN["short"]) / f), ".1f")
    r.save(c.out("we5"))


def we6():
    r = Report(); r.line("WE 48-6: warm layer, 1.2 m at 50 C over 35 C")
    Tl, Tp = IN["T_layer"], IN["T_in"]; rl, rp = c.water(Tl, "rho"), c.water(Tp, "rho")
    gp = m.reduced_gravity(rl, rp); r.kv("densities", f"{rl:.2f}, {rp:.2f} kg/m3"); r.kv("g'", gp, ".4f", "m/s2")
    r.kv("Ri", m.richardson(gp, IN["h"], IN["U_ret"]), ".1f")
    r.kv("gradient Ri with the 0.2 m interface", m.richardson(gp, IN["dz"], IN["U_ret"]), ".2f")
    r.kv("return speed that gives gradient Ri = 0.25", math.sqrt(gp * IN["dz"] / 0.25), ".3f", "m/s")
    k = c.water(42.0, "k"); cond = k * (Tl - Tp) / IN["dz"] * IN["A"]
    q, P = c.evap_power(Tl, IN["A"]); q0, P0 = c.evap_power(Tp, IN["A"])
    r.kv("conduction through 0.2 m", cond, ".0f", "W"); r.kv("evaporation at 50 C, at 35 C", f"{P / 1e3:.2f}, {P0 / 1e3:.2f} kW")
    r.kv("water evaporated at 50 C", q * 86400, ".0f", "kg/d"); r.kv("conduction + evaporation", (cond + P) / 1e3, ".2f", "kW")
    r.save(c.out("we6"))


if __name__ == "__main__":
    we1(); we2(); we3(); we4(); we5(); we6()
    for i in range(1, 7):
        print(open(c.out(f"we{i}"), encoding="utf-8").read())
