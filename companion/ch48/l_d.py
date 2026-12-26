"""Lessons d: the heat exchanger (LMTD, effectiveness-NTU, plate sizing, the
pool temperature the exchanger sets).  Outputs expected/l_d_*.txt"""
from __future__ import annotations

import math

import numpy as np
from scipy import optimize

import common as c
from common import m, Report

DUTY = c.P_NOM  # design duty: all reactor power, W (a teaching base, see lesson)


def streams(T_hot_out=None):
    """Hot (primary) and cold (secondary) capacity rates and temperatures."""
    rho_h = c.water(c.T_IN, "rho")
    mh = rho_h * c.Q_TOT
    cph = c.water(c.T_IN + 4.3, "cp")
    Ch = mh * cph
    rho_c = c.water(c.SEC["T_in_C"], "rho")
    mc = rho_c * c.SEC["flow_m3_h"] / 3600.0
    cpc = c.water(c.SEC["T_in_C"] + 4.0, "cp")
    Cc = mc * cpc
    Th_out = c.T_IN if T_hot_out is None else T_hot_out
    Th_in = Th_out + DUTY / Ch
    Tc_in = c.SEC["T_in_C"]
    Tc_out = Tc_in + DUTY / Cc
    return dict(Ch=Ch, Cc=Cc, Th_in=Th_in, Th_out=Th_out, Tc_in=Tc_in, Tc_out=Tc_out, mh=mh, mc=mc,
                cph=cph, cpc=cpc)


def lmtd():
    r = Report()
    s = streams()
    r.line("The design rating: temperatures and capacity rates")
    r.kv("hot side C_h = m cp", s["Ch"] / 1e6, ".4f", "MW/K")
    r.kv("cold side C_c = m cp", s["Cc"] / 1e6, ".4f", "MW/K")
    r.kv("hot in, hot out", f"{s['Th_in']:.2f} C, {s['Th_out']:.2f} C")
    r.kv("cold in, cold out", f"{s['Tc_in']:.2f} C, {s['Tc_out']:.2f} C")
    Lc = m.lmtd_counter(s["Th_in"], s["Th_out"], s["Tc_in"], s["Tc_out"])
    Lp = m.lmtd_parallel(s["Th_in"], s["Th_out"], s["Tc_in"], s["Tc_out"])
    d1 = s["Th_in"] - s["Tc_out"]
    d2 = s["Th_out"] - s["Tc_in"]
    r.kv("end differences", f"{d1:.2f} K and {d2:.2f} K")
    r.kv("arithmetic mean of them", 0.5 * (d1 + d2), ".3f", "K")
    r.kv("LMTD, counterflow", Lc, ".3f", "K")
    r.kv("UA = duty / LMTD", DUTY / Lc / 1e6, ".4f", "MW/K")
    pd1 = s["Th_in"] - s["Tc_in"]
    pd2 = s["Th_out"] - s["Tc_out"]
    r.kv("parallel flow: end differences", f"{pd1:.2f} K and {pd2:.2f} K")
    r.kv("LMTD, parallel", Lp, ".3f", "K")
    r.kv("UA parallel / UA counter", Lc / Lp, ".3f")
    # numerical integration of dq = U dA (Th - Tc) along the area
    UA = DUTY / Lc
    # march along area fraction x in [0,1]: counterflow, hot enters at x = 0
    n = 20000
    dx = 1.0 / n
    Th = s["Th_in"]
    # cold is known by energy balance: Tc(x) = Tc_out - (Th_in - Th)*Ch/Cc
    A = 0.0
    for _ in range(n):
        Tc = s["Tc_out"] - (s["Th_in"] - Th) * s["Ch"] / s["Cc"]
        q = UA * dx * (Th - Tc)
        Th -= q / s["Ch"]
    r.kv("integrated: hot outlet", Th, ".4f", "C")
    r.kv("analytic: hot outlet", s["Th_out"], ".4f", "C")
    r.line("(the integral marches the two balance equations along the area)")
    r.save(c.out("l_d_lmtd"))
    return Lc


def ntu():
    r = Report()
    s = streams()
    Cmin, Cmax = min(s["Ch"], s["Cc"]), max(s["Ch"], s["Cc"])
    Cr = Cmin / Cmax
    Lc = m.lmtd_counter(s["Th_in"], s["Th_out"], s["Tc_in"], s["Tc_out"])
    UA = DUTY / Lc
    NTU = UA / Cmin
    qmax = Cmin * (s["Th_in"] - s["Tc_in"])
    eps = DUTY / qmax
    r.line("Effectiveness and NTU of the design rating")
    r.kv("C_min, C_max", f"{Cmin/1e6:.4f}, {Cmax/1e6:.4f} MW/K")
    r.kv("capacity ratio Cr", Cr, ".4f")
    r.kv("q_max = C_min (Th_in - Tc_in)", qmax / 1e6, ".3f", "MW")
    r.kv("effectiveness eps = q / q_max", eps, ".4f")
    r.kv("NTU = UA / C_min", NTU, ".4f")
    r.kv("eps from NTU (counterflow formula)", m.eff_counter(NTU, Cr), ".4f")
    r.kv("NTU from eps (inverse formula)", m.ntu_counter(eps, Cr), ".4f")
    r.kv("eps parallel, same NTU", m.eff_parallel(NTU, Cr), ".4f")
    r.line()
    r.line("Limits of the counterflow formula")
    r.line("NTU     eps(Cr=0.83)  eps(Cr=1)   eps(Cr=0)")
    for x in (0.1, 0.5, 1.0, 2.0, 5.0, 20.0):
        r.line(f"{x:5.1f}   {m.eff_counter(x, Cr):10.4f}  {m.eff_counter(x, 1.0):9.4f}"
               f"  {1-math.exp(-x):9.4f}")
    r.line()
    r.line("Rating with a worse UA (what the exchanger does, not what it must do)")
    r.line("UA / UA_design  Th_out C   Tc_out C   duty MW  pool inlet shift K")
    for f in (1.0, 0.9, 0.8, 0.7, 0.5):
        # hold the primary inlet at the core outlet: iterate for the pool inlet
        def f_(Tin):
            Thi = Tin + DUTY / s["Ch"]
            Tho, Tco, q = m.hx_outlets(Thi, s["Tc_in"], s["Ch"], s["Cc"], UA * f)
            return Tho - Tin
        Tin = optimize.brentq(f_, 20.0, 90.0)
        Thi = Tin + DUTY / s["Ch"]
        Tho, Tco, q = m.hx_outlets(Thi, s["Tc_in"], s["Ch"], s["Cc"], UA * f)
        r.line(f"{f:12.2f}   {Tho:9.2f}  {Tco:9.2f}  {q/1e6:8.3f}  {Tin-c.T_IN:12.2f}")
    r.save(c.out("l_d_ntu"))
    return dict(eps=eps, NTU=NTU, UA=UA, Cr=Cr)


# ---------------------------------------------------------------- plate unit
def plate_unit(Np: int, Rf=None):
    """Thermal rating of a plate exchanger with Np heat-transfer plates."""
    s = streams()
    g = c.HX
    b = g["channel_gap_mm"] / 1e3
    W, L = g["plate_width_m"], g["plate_length_m"]
    Dh = 2 * b
    nch = (Np + 1) / 2.0                      # channels per side
    Th_m = 0.5 * (s["Th_in"] + s["Th_out"])
    Tc_m = 0.5 * (s["Tc_in"] + s["Tc_out"])
    out = {}
    for side, Q, T in (("hot", s["mh"] / c.water(Th_m, "rho"), Th_m),
                       ("cold", s["mc"] / c.water(Tc_m, "rho"), Tc_m)):
        rho, mu, k, Pr = c.water(T, "rho"), c.water(T, "mu"), c.water(T, "k"), c.prandtl(T)
        v = Q / (nch * W * b)
        Re = m.reynolds(rho, v, Dh, mu)
        Nu = m.nusselt_plate(Re, Pr, g["Nu_C"], g["Nu_Re_exp"], g["Nu_Pr_exp"])
        h = Nu * k / Dh
        dp = m.plate_dp(c.HXDP["f_C"], c.HXDP["f_Re_exp"], Re, L, Dh, rho, v, c.HXDP["port_K"],
                        Q / m.area_circle(c.PIPE["D_m"]))
        out[side] = dict(T=T, v=v, Re=Re, Pr=Pr, Nu=Nu, h=h, dp=dp, rho=rho)
    Rf1 = g["R_foul_each_side_m2K_W"] if Rf is None else Rf
    U = m.overall_U(out["hot"]["h"], out["cold"]["h"], g["plate_thickness_mm"] / 1e3, g["k_plate_W_mK"], Rf1)
    A = Np * W * L
    return dict(U=U, A=A, UA=U * A, nch=nch, **{k: v for k, v in out.items()})


def plate():
    r = Report()
    s = streams()
    Lc = m.lmtd_counter(s["Th_in"], s["Th_out"], s["Tc_in"], s["Tc_out"])
    UAreq = DUTY / Lc
    r.line("WE 48-2: plate exchanger sized for the design rating")
    r.kv("required UA", UAreq / 1e6, ".4f", "MW/K")
    sol = optimize.brentq(lambda x: plate_unit(x)["UA"] - UAreq, 20.0, 1500.0)
    Np = math.ceil(sol)
    u = plate_unit(Np)
    r.kv("plates for UA = UA required (real)", sol, ".1f")
    r.kv("plates, rounded up", Np, "d")
    for side in ("hot", "cold"):
        d = u[side]
        r.line(f"{side} side at {d['T']:.1f} C: v {d['v']:.3f} m/s, Re {d['Re']:.0f}, "
               f"Pr {d['Pr']:.2f}")
        r.line(f"   Nu {d['Nu']:.1f}, h {d['h']:.0f} W/(m2 K), dp {d['dp']/1e3:.1f} kPa "
               f"= {d['dp']/(d['rho']*m.G):.2f} m")
    g = c.HX
    t, k = g["plate_thickness_mm"] / 1e3, g["k_plate_W_mK"]
    r.line("resistance shares of 1/U (m2 K/W):")
    for nm, val in (("hot film 1/h", 1 / u["hot"]["h"]), ("cold film 1/h", 1 / u["cold"]["h"]),
                    ("fouling, two sides", 2 * g["R_foul_each_side_m2K_W"]), ("plate t/k", t / k)):
        r.line(f"   {nm:20s} {val:.3e}   {100*val/(1/u['U']):5.1f} %")
    r.kv("U", u["U"], ".0f", "W/(m2 K)")
    r.kv("area (plates x W x L)", u["A"], ".1f", "m2")
    r.kv("UA of the rounded unit", u["UA"] / 1e6, ".4f", "MW/K")
    r.kv("margin UA / UA required", u["UA"] / UAreq, ".4f")
    # clean unit
    uc = plate_unit(Np, Rf=0.0)
    r.kv("clean U (no fouling)", uc["U"], ".0f", "W/(m2 K)")
    r.kv("fouling cost in UA", 1 - u["UA"] / uc["UA"], ".4f")
    r.line("sensitivity of the plate count to the correlation coefficient C:")
    for f in (0.5, 0.75, 1.0, 1.5):
        orig = c.HX["Nu_C"]
        c.HX["Nu_C"] = orig * f
        sol_f = optimize.brentq(lambda x: plate_unit(x)["UA"] - UAreq, 20.0, 5000.0)
        c.HX["Nu_C"] = orig
        r.line(f"   C x {f:4.2f} -> {sol_f:7.1f} plates")
    r.save(c.out("l_d_plate"))
    return dict(Np=Np, u=u, sol=sol, UAreq=UAreq)


def pooltemp():
    r = Report()
    s = streams()
    Lc = m.lmtd_counter(s["Th_in"], s["Th_out"], s["Tc_in"], s["Tc_out"])
    UA = DUTY / Lc
    Cmin = min(s["Ch"], s["Cc"])
    eps = m.eff_counter(UA / Cmin, Cmin / max(s["Ch"], s["Cc"]))
    G = eps * s["Ch"] / (1 - eps)
    rho, cp = c.water(c.T_POOL0, "rho"), c.water(c.T_POOL0, "cp")
    Mcp = rho * c.V_POOL * cp
    tau = Mcp / G
    r.line("The pool temperature the exchanger sets (hot side is C_min)")
    r.kv("effectiveness", eps, ".4f")
    r.kv("steady approach T_in - T_sec = dT_h (1-eps)/eps", (DUTY / s["Ch"]) * (1 - eps) / eps, ".3f", "K")
    r.kv("lumped conductance G = eps C_h /(1-eps)", G / 1e6, ".4f", "MW/K")
    r.kv("pool M cp (Chapter 22)", Mcp / 1e6, ".1f", "MJ/K")
    r.kv("time constant tau = M cp / G", tau, ".0f", "s")
    r.kv("tau in minutes", tau / 60, ".2f", "min")
    r.line()
    r.line("Secondary inlet temperature against the pool inlet temperature")
    r.line("T_sec C   pool inlet C   hot out vs benchmark 38 C")
    for ts in (20.0, 25.0, 30.0, 35.0, 40.0):
        Tp = ts + (DUTY / s["Ch"]) * (1 - eps) / eps
        r.line(f"{ts:7.1f}   {Tp:11.2f}   {Tp-c.T_IN:+8.2f} K")
    r.line()
    r.line("Step of +10 K in the secondary inlet: pool inlet against time")
    r.line("t min   T_in C   fraction of the step")
    T0 = c.T_IN
    for tm in (0, 5, 10, 20, 30, 60):
        f = 1 - math.exp(-tm * 60 / tau)
        r.line(f"{tm:5d}   {T0+10*f:6.2f}   {f:6.3f}")
    # numerical integration of dT/dt = (P - G (T - Ts))/Mcp for the same step
    Ts0, Ts1 = c.SEC["T_in_C"], c.SEC["T_in_C"] + 10.0
    Tss = Ts0 + (DUTY / s["Ch"]) * (1 - eps) / eps
    T, dt, t = Tss, 1.0, 0.0
    while t < 600:
        T += dt * (DUTY - G * (T - Ts1)) / Mcp
        t += dt
    ana = Ts1 + (DUTY / s["Ch"]) * (1 - eps) / eps - 10.0 * math.exp(-600 / tau)
    r.kv("Euler 1 s, T at 10 min", T, ".4f", "C")
    r.kv("closed form, T at 10 min", ana, ".4f", "C")
    r.save(c.out("l_d_pool"))
    return dict(tau=tau, G=G, eps=eps)


if __name__ == "__main__":
    lmtd()
    ntu()
    plate()
    pooltemp()
    print("wrote l_d_*.txt")
