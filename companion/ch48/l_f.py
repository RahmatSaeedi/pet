"""Lessons f: flywheel coastdown and the flywheel itself.
Outputs expected/l_f_coast.txt, l_f_flywheel.txt"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import m, Report

RHO = c.water(c.T_IN, "rho")
OMEGA0 = 2 * math.pi * c.PUMP22["speed_rpm"] / 60.0
P_SHAFT = m.hydraulic_power(RHO, c.Q_TOT, c.PUMP22["head_m"]) / c.PUMP22["efficiency"]
I_ROT = float(c.PUMP22["I_rotor_kgm2"])
I_FLY = float(c.PUMP22["I_flywheel_kgm2"])


def coast():
    r = Report()
    r.line("WE 48-4: flywheel inertia against the coastdown time constant")
    r.kv("speed, omega0", f"{c.PUMP22['speed_rpm']:.0f} rpm, {OMEGA0:.2f} rad/s")
    r.kv("shaft power at the benchmark flow", P_SHAFT / 1e3, ".2f", "kW")
    r.kv("torque T0 = P / omega0", P_SHAFT / OMEGA0, ".1f", "N m")
    tau_chk = [m.tau_from_inertia(I, OMEGA0, P_SHAFT) for I in (I_ROT, I_ROT + I_FLY)]
    r.kv("tau, rotor only (I = 2)", tau_chk[0], ".3f", "s")
    r.kv("tau, rotor + flywheel (I = 52)", tau_chk[1], ".3f", "s")
    r.kv("Chapter 22 flywheel_tau, I = 52", c.m22.flywheel_tau(I_ROT + I_FLY, OMEGA0, P_SHAFT), ".3f", "s")
    r.kv("stored energy 1/2 I w0^2", 0.5 * (I_ROT + I_FLY) * OMEGA0 ** 2 / 1e3, ".1f", "kJ")
    r.kv("stored energy / (P_shaft x 1 s)", 0.5 * (I_ROT + I_FLY) * OMEGA0 ** 2 / P_SHAFT, ".2f", "s")
    r.line()
    r.line("inertia needed for a chosen time to half flow (t_half = tau):")
    r.line("t_half s   I kg m2   I / I_pump(52)   stored energy kJ")
    for th in (1.0, 5.0, 10.0, 14.78, 20.0, 30.0, 60.0):
        I = m.inertia_for_tau(th, OMEGA0, P_SHAFT)
        r.line(f"{th:8.2f}   {I:8.2f}   {I/(I_ROT+I_FLY):12.3f}   {0.5*I*OMEGA0**2/1e3:12.1f}")
    r.line()
    tau = tau_chk[1]
    r.line("flow fraction against time for I = 52 (hyperbolic) and for exponential")
    r.line("t s    1/(1+t/tau)   exp(-t/tau)   volume coasted / (Q0 s)")
    for t in (0, 1, 5, 10, 14.777, 30, 60, 120):
        h = float(m.hyp_flow_ratio(t, tau))
        e = math.exp(-t / tau)
        vol = c.m22.coasted_volume(tau, t, "hyp")
        r.line(f"{t:6.1f}  {h:10.4f}   {e:10.4f}   {vol:10.2f}")
    r.line()
    r.line("time to reach 50 %, 15 %, 5 % of the flow:")
    for rr in (0.5, 0.15, 0.05):
        r.line(f"   {rr*100:4.0f} %   hyperbolic {m.time_to_ratio(rr, tau):7.2f} s   "
               f"exponential {tau*math.log(1/rr):7.2f} s")
    r.line()
    # numerical integration of the torque balance, I w' = -T0 (w/w0)^2
    I = I_ROT + I_FLY
    T0 = P_SHAFT / OMEGA0
    w, t, dt = OMEGA0, 0.0, 1e-3
    out = {}
    marks = [1.0, 10.0, 30.0, 60.0]
    k = 0
    while t < 60.0 + 1e-9:
        # RK4 on dw/dt = -T0 (w/w0)^2 / I
        f = lambda x: -T0 * (x / OMEGA0) ** 2 / I
        k1 = f(w); k2 = f(w + 0.5 * dt * k1); k3 = f(w + 0.5 * dt * k2); k4 = f(w + dt * k3)
        w += dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        t += dt
        for mk in marks:
            if abs(t - mk) < 0.5 * dt:
                out[mk] = w / OMEGA0
    r.line("RK4 integration of I dw/dt = -T0 (w/w0)^2 against the closed form")
    for mk in marks:
        r.line(f"   t {mk:5.1f} s   RK4 {out[mk]:.6f}   closed {float(m.hyp_flow_ratio(mk, tau)):.6f}")
    r.save(c.out("l_f_coast"))
    return dict(tau=tau)


def flywheel():
    r = Report()
    F = c.FLY
    I = I_FLY
    R = m.disc_radius_for_inertia(I, F["rho_steel_kg_m3"], F["thickness_over_radius"])
    t = F["thickness_over_radius"] * R
    mass = F["rho_steel_kg_m3"] * math.pi * R * R * t
    r.line("The flywheel of lesson f-coast as a solid steel disc")
    r.kv("required I", I, ".1f", "kg m2")
    r.kv("t/R chosen", F["thickness_over_radius"], ".2f")
    r.kv("radius R", R, ".4f", "m")
    r.kv("thickness t", t, ".4f", "m")
    r.kv("mass", mass, ".1f", "kg")
    r.kv("check I = m R^2 / 2", 0.5 * mass * R * R, ".3f", "kg m2")
    r.kv("rim speed omega R", OMEGA0 * R, ".2f", "m/s")
    s = m.disc_hoop_stress(F["rho_steel_kg_m3"], F["nu_steel"], OMEGA0, R)
    r.kv("centre stress (3+nu)/8 rho w^2 R^2", s / 1e6, ".2f", "MPa")
    srim = (1 - F["nu_steel"]) / 4 * F["rho_steel_kg_m3"] * OMEGA0 ** 2 * R ** 2
    r.kv("edge stress (1-nu)/4 rho w^2 R^2", srim / 1e6, ".2f", "MPa")
    r.line("(a stress is a SCALE here; no allowable stress appears in this book)")
    r.line()
    r.line("same inertia, different shape (thin-disc formula: keep t/R at 0.5 or less)")
    r.line("t/R    R m     t m     mass kg   rim m/s   centre MPa")
    for tr in (0.05, 0.10, 0.25, 0.50):
        Rr = m.disc_radius_for_inertia(I, F["rho_steel_kg_m3"], tr)
        ms = F["rho_steel_kg_m3"] * math.pi * Rr * Rr * tr * Rr
        sr = m.disc_hoop_stress(F["rho_steel_kg_m3"], F["nu_steel"], OMEGA0, Rr)
        r.line(f"{tr:4.2f}  {Rr:6.3f}  {tr*Rr:6.3f}  {ms:8.1f}  {OMEGA0*Rr:8.2f}  {sr/1e6:9.2f}")
    r.line()
    r.line("stress scales as the speed squared (overspeed in the same disc):")
    for k in (1.0, 1.1, 1.25, 1.5, 2.0):
        sk = m.disc_hoop_stress(F["rho_steel_kg_m3"], F["nu_steel"], k * OMEGA0, R)
        r.line(f"   n x {k:4.2f}   stress {sk/1e6:7.2f} MPa   energy {0.5*I*(k*OMEGA0)**2/1e3:8.1f} kJ")
    r.line()
    r.line("energy per kilogram and the time constant it buys:")
    r.kv("E / mass (flywheel only)", 0.5 * I * OMEGA0 ** 2 / mass / 1e3, ".2f", "kJ/kg")
    r.kv("tau bought by the flywheel alone", m.tau_from_inertia(I, OMEGA0, P_SHAFT), ".3f", "s")
    r.kv("tau bought per tonne of steel", m.tau_from_inertia(I, OMEGA0, P_SHAFT) / (mass / 1e3), ".2f", "s/t")
    r.save(c.out("l_f_flywheel"))
    return dict(R=R, mass=mass, stress=s)


if __name__ == "__main__":
    coast()
    flywheel()
    print("wrote l_f_*.txt")
