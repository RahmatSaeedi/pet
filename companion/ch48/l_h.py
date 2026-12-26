"""Lessons h: plume and mixing, the hot-water layer, N-16 in the loop, the
decay tank and the pool surface.  Outputs expected/l_h_*.txt"""
from __future__ import annotations

import math
import re

import numpy as np
from scipy import optimize

import common as c
from common import m, Report

V, A_S, CORE_TOP = c.V_POOL, c.A_SURF, c.CORE_TOP
LAM = c.lam_n16()
S = c.STRAT


def plume():
    r = Report()
    T = 45.0
    rho, cp, beta = c.water(T, "rho"), c.water(T, "cp"), c.beta_water(T)
    r.line("Buoyant plume above a decaying core (pumps stopped)")
    r.kv("beta at 45 C", beta, ".3e", "1/K")
    r.kv("pool turn-over time V / Q_loop", V / c.Q_TOT, ".0f", "s")
    r.kv("turn-overs per hour at 1000 m3/h", 3600 / (V / c.Q_TOT), ".2f")
    r.line()
    r.line("t       P kW    B m4/s3     w at 4 m   rise time 0.5 m to 8.5 m")
    zc = 0.5
    for lab, t in (("1 min", 60.0), ("10 min", 600.0), ("1 h", 3600.0), ("1 d", 86400.0)):
        P = c.decay_ratio(t) * c.P_NOM
        B = m.buoyancy_flux(beta, P, rho, cp)
        w4 = m.plume_velocity(B, 4.0, S["plume_C"])
        tr = 3.0 / (4.0 * S["plume_C"] * B ** (1 / 3)) * (CORE_TOP ** (4 / 3) - zc ** (4 / 3))
        r.line(f"{lab:6s} {P/1e3:6.1f}  {B:9.3e}  {w4:8.3f}   {tr:9.1f} s")
    r.line()
    P = c.decay_ratio(3600.0) * c.P_NOM
    B = m.buoyancy_flux(beta, P, rho, cp)
    r.line("speed along the rise at 1 h (w ~ z^-1/3: slower with height):")
    for z in (0.5, 1.0, 2.0, 4.0, 8.0):
        r.line(f"   z {z:4.1f} m   w {m.plume_velocity(B, z, S['plume_C']):6.3f} m/s")
    r.line()
    r.line("N-16 left after the plume rise (Chapter 32 half-life, 7.13 s)")
    for lab, t in (("1 min", 60.0), ("1 h", 3600.0)):
        P = c.decay_ratio(t) * c.P_NOM
        B = m.buoyancy_flux(beta, P, rho, cp)
        tr = 3.0 / (4.0 * S["plume_C"] * B ** (1 / 3)) * (CORE_TOP ** (4 / 3) - zc ** (4 / 3))
        r.line(f"   {lab:6s} rise {tr:7.1f} s   exp(-lam t) {math.exp(-LAM*tr):.3e}")
    r.line("(plume constant 4: inside the measured range; time scales as 1/constant)")
    P = c.decay_ratio(60.0) * c.P_NOM
    B1 = m.buoyancy_flux(beta, P, rho, cp)
    for C in (S["plume_C_low"], S["plume_C"], S["plume_C_high"]):
        r.line(f"   constant {C:3.1f}   rise at 1 min {3.0/(4.0*C*B1**(1/3))*(CORE_TOP**(4/3)-zc**(4/3)):6.1f} s   w(4 m) {m.plume_velocity(B1, 4.0, C):.3f} m/s")
    r.save(c.out("l_h_plume"))
    return dict(B=B)


def layer():
    r = Report()
    T_p, T_l = c.T_POOL0, S["T_layer_C"]
    rho_p, rho_l = c.water(T_p, "rho"), c.water(T_l, "rho")
    gp = m.reduced_gravity(rho_l, rho_p)
    h = S["layer_thickness_m"]
    U = S["return_flow_m_s"]
    r.line("WE 48-6: a hot-water layer of 1.5 m at 55 C on a pool at 38 C")
    r.kv("density of the pool water, of the layer", f"{rho_p:.2f}, {rho_l:.2f} kg/m3")
    r.kv("relative density step", (rho_p - rho_l) / rho_p, ".4f")
    r.kv("reduced gravity g'", gp, ".4f", "m/s2")
    r.kv("layer weight deficit per m2 (g' h)", gp * h, ".4f", "m2/s2")
    r.kv("assumed horizontal return speed", U, ".3f", "m/s")
    Ri = m.richardson(gp, h, U)
    r.kv("bulk Richardson number g' h / U^2", Ri, ".1f")
    dl = S["interface_thickness_m"]
    Rig = m.richardson(gp, dl, U)
    r.kv("gradient Richardson number g' delta / U^2, delta 0.2 m", Rig, ".2f")
    r.kv("reference value (assumed; belongs to the GRADIENT number)", S["mixing_Ri_crit"], ".2f")
    r.kv("gradient number / reference", Rig / S["mixing_Ri_crit"], ".1f")
    Ucrit = math.sqrt(gp * dl / S["mixing_Ri_crit"])
    r.kv("speed at which the gradient number equals the reference", Ucrit, ".3f", "m/s")
    r.line()
    kw = c.water(0.5 * (T_p + T_l), "k")
    alpha = kw / (c.water(0.5 * (T_p + T_l), "rho") * c.water(0.5 * (T_p + T_l), "cp"))
    r.kv("thermal diffusivity of water", alpha, ".3e", "m2/s")
    for lab, L in (("interface 0.2 m", S["interface_thickness_m"]), ("whole layer 1.5 m", h)):
        r.kv(f"diffusion time L^2/alpha, {lab}", m.diffusion_time(L, alpha) / 86400, ".1f", "d")
    dT = T_l - T_p
    qpp = kw * dT / S["interface_thickness_m"]
    Pc = qpp * A_S
    r.line()
    r.line("heat balance that holds the layer (kW)")
    r.kv("conduction through the interface k dT/delta", qpp, ".1f", "W/m2")
    r.kv("  over 24 m2", Pc / 1e3, ".2f", "kW")
    q55, P55 = c.evap_power(T_l)
    q38, P38 = c.evap_power(T_p)
    r.kv("evaporation heat of the surface at 55 C", P55 / 1e3, ".2f", "kW")
    r.kv("evaporation heat of the surface at 38 C", P38 / 1e3, ".2f", "kW")
    r.kv("evaporation, hot layer / without layer", P55 / P38, ".2f")
    r.kv("evaporated water at 55 C", q55 * 86400 / 1e3, ".3f", "m3/day")
    tot = Pc + P55 - P38
    r.kv("extra heat the layer needs over the cool pool", tot / 1e3, ".2f", "kW")
    hold = Pc + P55
    r.kv("all heat the layer gives away (conduction + evaporation)", hold / 1e3, ".2f", "kW")
    Eb = rho_l * h * A_S * c.water(0.5 * (T_p + T_l), "cp") * dT
    r.kv("heat to build the layer from 38 C water", Eb / 1e9, ".2f", "GJ")
    r.kv("  = seconds of the 10 MW core", Eb / c.P_NOM, ".0f", "s")
    r.kv("  spent at the extra power in", Eb / tot / 86400, ".1f", "d")
    r.kv("as a share of the 10 MW reactor power", tot / c.P_NOM, ".5f")
    r.line()
    r.line("the plume trapped under the layer: core outlet 46.7 C against 55 C")
    rho_o = c.water(c.T_IN + 8.674, "rho")
    gpo = m.reduced_gravity(rho_l, rho_o)
    r.kv("plume (outlet) density", rho_o, ".2f", "kg/m3")
    r.kv("g' between outlet water and layer", gpo, ".4f", "m/s2")
    for w in (0.1, 0.3, 1.0):
        r.line(f"   rising at {w:3.1f} m/s: overshoot w^2/(2 g') = {w*w/(2*gpo):6.3f} m")
    r.line("layer temperature against the outlet temperature (g' of the step):")
    for Tl in (40.0, 47.0, 50.0, 55.0, 60.0):
        gg = m.reduced_gravity(c.water(Tl, "rho"), rho_o)
        r.line(f"   layer {Tl:4.1f} C   g' = {gg:+.4f} m/s2   {'trapped' if gg > 0 else 'plume rises through'}")
    r.save(c.out("l_h_layer"))
    return dict(Ri=Ri, Rig=Rig, tot=tot, P55=P55)


def _ch32_flow_cm3_s():
    p = c.os.path.join(c.ROOT, "companion", "ch32", "expected", "l_d3_pipe.txt")
    with open(p, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("flow from lesson d"):
                return float(ln.split()[-2]) if "cm3/s" in ln else float(ln.split()[-1])
    raise RuntimeError("Chapter 32 flow line not found")


def source():
    r = Report()
    C0 = c.ch32("n16.concentration_core_exit")
    hold = c.ch32("n16.hold_time_per_decade")
    Qch = _ch32_flow_cm3_s()
    Qtot = c.Q_TOT * 1e6
    r.line("N-16 at the core exit and along the primary loop (Chapter 32 keys by name)")
    r.kv("half-life from Chapter 32 data", math.log(2) / LAM, ".2f", "s")
    r.kv("decay constant", LAM, ".5f", "1/s")
    r.kv("concentration at the core exit (key)", C0, ".4e", "Bq/cm3")
    r.kv("rate per O-16 atom (key)", c.ch32("n16.rate_per_O16_atom"), ".4e", "1/s")
    r.kv("hold time per decade (key)", hold, ".4f", "s")
    r.kv("ln10 / lambda (our own arithmetic)", math.log(10) / LAM, ".4f", "s")
    r.kv("flow basis of that concentration (Ch 32)", Qch / 1e6 * 3600, ".1f", "m3/h")
    r.kv("benchmark loop flow", Qtot / 1e6 * 3600, ".1f", "m3/h")
    r.kv("flow ratio channels / loop", Qch / Qtot, ".4f")
    r.line()
    inv = C0 * Qch / LAM
    r.kv("activity leaving the core per second", C0 * Qch, ".4e", "Bq")
    r.kv("inventory N-16 in an endless pipe: rate / lambda", inv, ".4e", "Bq")
    r.kv("same, in TBq", inv / 1e12, ".2f")
    inv_b = C0 * Qtot / LAM
    r.kv("bound with the whole loop flow", inv_b / 1e12, ".2f", "TBq")
    r.kv("bound / value - 1 (loose by)", inv_b / inv - 1, ".4f")
    r.line()
    r.line("fraction left after a delay (plug flow), by position along the loop")
    r.line("delay s   exp(-lam t)   decades   Bq/cm3 (no dilution)")
    for t in (0.0, c.N16T["loop_pipe_transit_s"], 10.0, 30.0, 60.0, 120.0, 240.0):
        f = math.exp(-LAM * t)
        r.line(f"{t:7.1f}   {f:10.4e}  {t/hold:7.3f}   {C0*f:12.4e}")
    r.line()
    r.line("the loop is long compared with the half-life:")
    r.kv("pool turn-over time", V / c.Q_TOT, ".0f", "s")
    r.kv("lambda x turn-over", LAM * V / c.Q_TOT, ".1f")
    r.kv("exp(-lambda x turn-over): plug flow through the pool", math.exp(-LAM * V / c.Q_TOT), ".2e")
    r.kv("1/(1 + lambda x turn-over): fully mixed pool", 1.0 / (1.0 + LAM * V / c.Q_TOT), ".4f")
    r.save(c.out("l_h_source"))
    return dict(inv=inv, hold=hold)


def tank():
    r = Report()
    t_h = c.N16T["decay_tank_hold_s"]
    n = c.N16T["tank_baffle_n_cells"]
    hold = c.ch32("n16.hold_time_per_decade")
    Qtot = c.Q_TOT
    r.line("WE 48-5: decay tank, residence time and the N-16 reduction")
    r.kv("hold-up time tau (assumed)", t_h, ".1f", "s")
    r.kv("tank volume V = Q tau at 1000 m3/h", Qtot * t_h, ".2f", "m3")
    pf = m.plug_flow_factor(LAM, t_h)
    mx = m.mixed_tank_factor(LAM, t_h)
    ns = m.tanks_in_series_factor(LAM, t_h, n)
    r.kv("lambda tau", LAM * t_h, ".4f")
    r.kv("plug flow  exp(-lambda tau)", pf, ".4e")
    r.kv("  by the Chapter 32 hold time", 10 ** (-t_h / hold), ".4e")
    r.kv("one well-mixed tank 1/(1+lambda tau)", mx, ".4e")
    r.kv(f"{n} equal cells in series", ns, ".4e")
    r.kv("mixed / plug", mx / pf, ".1f")
    r.kv("8 cells / plug", ns / pf, ".2f")
    r.line()
    r.line("cells in series, same total volume (tau = 60 s):")
    r.line("cells N   factor        factor / plug")
    for k in (1, 2, 4, 8, 16, 64):
        f = m.tanks_in_series_factor(LAM, t_h, k)
        r.line(f"{k:7d}   {f:10.4e}   {f/pf:10.2f}")
    r.line()
    r.line("hold-up needed for a reduction by 100 and by 1000:")
    r.line("reduction   plug tau s   plug V m3   mixed tau s   mixed V m3  8 cells tau s")
    for R in (100.0, 1000.0):
        tp = math.log(R) / LAM
        tm = (R - 1.0) / LAM
        t8 = n * (R ** (1.0 / n) - 1.0) / LAM
        r.line(f"{R:8.0f}   {tp:9.1f}   {Qtot*tp:9.2f}   {tm:10.1f}   {Qtot*tm:10.1f}   {t8:11.1f}")
    r.line()
    # numerical check of tank-in-series by integrating the cells
    N = n
    dt = 0.01
    x = np.zeros(N)
    Cin = 1.0
    t = 0.0
    k = N / t_h
    while t < 600.0:
        prev = Cin
        for i in range(N):
            dx = k * (prev - x[i]) - LAM * x[i]
            x[i] += dt * dx
            prev = x[i]
        t += dt
    r.kv("steady outlet of 8 integrated cells (Euler)", x[-1], ".4e")
    r.kv("closed form (1+lambda tau/N)^-N", ns, ".4e")
    r.save(c.out("l_h_tank"))
    return dict(pf=pf, mx=mx, ns=ns, V=Qtot * t_h)


def surface():
    r = Report()
    r.line("Kerma rate at the surface of water that carries N-16 (semi-infinite)")
    lines = c.data.nuclear()["photon32"]["nuclides"]["N-16"]["lines"]
    Ew, muw, _ = c.photon_table("water")
    Ea, _, _ = c.photon_table("air")
    air = c.data.nuclear()["air32"]
    Eair = np.array(air["E_MeV"], float)
    men_air = np.array(air["mu_en_rho_cm2_g"], float)
    MEV_J = 1.602176634e-13
    tot = 0.0
    r.line("E MeV    yield    mu cm-1   psi MeV/cm2/s  mu_en_air  kerma part")
    for ln in lines:
        E, y = ln[0] / 1000.0, ln[1]
        if E < 0.03 or y < 1e-4:
            continue
        mu = c.loglog(Ew, Ew, muw, E)
        me = c.loglog(Eair, Eair, men_air, E)
        psi = m.semi_infinite_flux(y * E, mu)       # per (Bq/cm3)
        k = psi * me * MEV_J * 1e3 * 3600.0           # Gy/h per Bq/cm3
        tot += k
        r.line(f"{E:6.3f}  {y:7.4f}  {mu:8.5f}  {psi:12.4e}  {me:9.5f}  {k:10.3e}")
    r.kv("kerma rate per Bq/cm3 at the surface", tot, ".4e", "Gy/h")
    # second route: integrate the point kernel over the half space in cylinders
    from scipy import integrate
    mu6 = c.loglog(Ew, Ew, muw, 6.129)
    f = lambda z, rho: 2 * math.pi * rho * math.exp(-mu6 * math.hypot(rho, z)) / (4 * math.pi * (rho * rho + z * z))
    L = 40.0 / mu6
    num, _ = integrate.dblquad(f, 0.0, L, lambda rho: 1e-9, lambda rho: L)
    r.kv("6.129 MeV: S/(2 mu) analytic", 1.0 / (2 * mu6), ".5f", "cm")
    r.kv("6.129 MeV: kernel integral, cylinders", num, ".5f", "cm")
    r.kv("  in uGy/h per (Bq/cm3)", tot * 1e6, ".4f")
    r.kv("point-source constant (Chapter 32 key)", c.ch32("gammaK.N-16"), ".4f", "uGy m2/(MBq h)")
    r.line("(uncollided only: no buildup, so a LOWER bound; the book holds water")
    r.line(" buildup only to 2 MeV)")
    r.line()
    C0 = c.ch32("n16.concentration_core_exit")
    r.line("concentration reaching the surface and the kerma it would give if NOT diluted")
    r.line("route                 time s  exp(-lam t)   Bq/cm3       uGy/h")
    for nm, t in (("upward jet 1 m/s", CORE_TOP / c.N16T["pool_rise_m_s_upflow_jet"]),
                  ("upward plume 0.1 m/s", CORE_TOP / c.N16T["pool_rise_m_s_plume"]),
                  ("plume + 60 s decay tank", CORE_TOP / c.N16T["pool_rise_m_s_plume"] + 60.0)):
        f = math.exp(-LAM * t)
        r.line(f"{nm:22s} {t:6.1f}  {f:10.3e}  {C0*f:10.3e}  {C0*f*tot*1e6:10.3e}")
    r.line()
    r.line("dilution needed for the surface water to stay below 1 uGy/h:")
    for nm, t in (("upward jet", CORE_TOP / c.N16T["pool_rise_m_s_upflow_jet"]),
                  ("upward plume", CORE_TOP / c.N16T["pool_rise_m_s_plume"])):
        f = math.exp(-LAM * t)
        r.line(f"   {nm:14s} dilution factor {C0*f*tot*1e6/1.0:12.3e}")
    r.line("(1 uGy/h is a yardstick for the arithmetic only, not a limit)")
    r.line()
    r.line("depth of water that makes the 6.129 MeV line negligible (uncollided):")
    mu6 = c.loglog(Ew, Ew, muw, 6.129)
    for z in (0.5, 1.0, 2.0, 3.0, 5.0):
        r.line(f"   {z:3.1f} m of water   exp(-mu z) {math.exp(-mu6*z*100):.3e}")
    r.save(c.out("l_h_surface"))
    return dict(k=tot)


if __name__ == "__main__":
    plume()
    layer()
    source()
    tank()
    surface()
    print("wrote l_h_*.txt")
