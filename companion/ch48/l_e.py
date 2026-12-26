"""Lessons e: piping losses, system curve, pump, NPSH, water hammer, flow
measurement.  Outputs expected/l_e_*.txt"""
from __future__ import annotations

import math

import numpy as np
from scipy import optimize

import common as c
import l_d
from common import m, Report

RHO = c.water(c.T_IN, "rho")
MU = c.water(c.T_IN, "mu")
D = c.PIPE["D_m"]
A_P = m.area_circle(D)
K_FIT = (c.PIPE["K_elbow90"] * c.PIPE["n_elbow90"] + c.PIPE["K_tee_branch"] * c.PIPE["n_tee"]
         + c.PIPE["K_gate_open"] * c.PIPE["n_gate"] + c.PIPE["K_check"] * c.PIPE["n_check"]
         + c.PIPE["K_butterfly"] * c.PIPE["n_butterfly"] + c.PIPE["K_entrance"]
         + c.PIPE["K_exit"] + c.PIPE["K_diffuser_outlet"])
REL = c.PIPE["roughness_mm"] / 1e3 / D
H_PUMP = float(c.PUMP22["head_m"])
Q_D = c.Q_TOT


def budget():
    """Head of each item of the loop at the benchmark flow (m of water)."""
    v = Q_D / A_P
    Re = RHO * v * D / MU
    f = m.friction_colebrook(Re, REL)
    core = float(c.ch20("dp_core_Pa")) / (RHO * m.G)
    hx = l_d.plate_unit(l_d_np())["hot"]["dp"] / (RHO * m.G)
    fit = K_FIT * v * v / (2 * m.G)
    return dict(v=v, Re=Re, f=f, core=core, hx=hx, fit=fit)


_NP = {}


def l_d_np():
    if "n" not in _NP:
        _NP["n"] = _plates()
    return _NP["n"]


def _plates():
    s = l_d.streams()
    Lc = m.lmtd_counter(s["Th_in"], s["Th_out"], s["Tc_in"], s["Tc_out"])
    UAreq = l_d.DUTY / Lc
    sol = optimize.brentq(lambda x: l_d.plate_unit(x)["UA"] - UAreq, 20.0, 1500.0)
    return math.ceil(sol)


def loss():
    r = Report()
    b = budget()
    r.line("Flow in the main pipe at the benchmark flow")
    r.kv("pipe D, area", f"{D:.2f} m, {A_P*1e4:.1f} cm2")
    r.kv("speed v = Q/A", b["v"], ".3f", "m/s")
    r.kv("Reynolds number", b["Re"], ".4g")
    r.kv("relative roughness", REL, ".3e")
    fc = m.friction_colebrook(b["Re"], REL)
    fs = m.friction_swamee_jain(b["Re"], REL)
    fb = m.friction_blasius(b["Re"])
    r.kv("f Colebrook (implicit)", fc, ".5f")
    r.kv("f Swamee-Jain (explicit)", fs, ".5f")
    r.kv("Swamee-Jain / Colebrook - 1", fs / fc - 1, "+.2e")
    r.kv("f Blasius (smooth, Re small)", fb, ".5f")
    r.kv("Blasius / Colebrook - 1", fb / fc - 1, "+.2e")
    r.line()
    r.line("friction factor against Reynolds number (relative roughness above)")
    r.line("Re          Colebrook  Swamee-Jain  Blasius   laminar 64/Re")
    for Re in (2e3, 5e3, 2e4, 1e5, 1e6, 1e7):
        lam = m.friction_laminar(Re) if Re < 2300 else float("nan")
        r.line(f"{Re:9.0e}   {m.friction_colebrook(Re, REL) if Re>4000 else float('nan'):8.5f}   "
               f"{m.friction_swamee_jain(Re, REL):9.5f}   {m.friction_blasius(Re):7.5f}   "
               f"{lam:9.4f}")
    r.line()
    r.line("Sum of the loss coefficients of the fittings")
    P = c.PIPE
    r.line(f"  8 elbows {P['K_elbow90']*P['n_elbow90']:.2f}, 2 tees {P['K_tee_branch']*P['n_tee']:.2f}, "
           f"2 gates {P['K_gate_open']*P['n_gate']:.2f}, check {P['K_check']:.2f}")
    r.line(f"  butterfly {P['K_butterfly']:.2f}, entrance {P['K_entrance']:.2f}, exit {P['K_exit']:.2f}, "
           f"diffuser {P['K_diffuser_outlet']:.2f}")
    r.kv("sum K of the fittings", K_FIT, ".2f")
    r.kv("dynamic head v^2/(2 g)", b["v"] ** 2 / (2 * m.G), ".4f", "m")
    r.kv("fittings, K sum x dynamic head", b["fit"], ".3f", "m")
    r.line()
    # budget with equivalent length from the pump head, throttle valve
    pipe_fric_per_m = b["f"] / D * b["v"] ** 2 / (2 * m.G)
    r.line("Budget of the loop at 1000 m3/h (m of water) - lengths are a choice")
    L_pipe = c.PIPE["L_total_m"]
    fr = pipe_fric_per_m * L_pipe
    unthrottled = b["core"] + b["hx"] + b["fit"] + fr
    thr = H_PUMP - unthrottled
    r.kv("core (Chapter 20 dp_core)", b["core"], ".3f")
    r.kv("exchanger, primary side (lesson d)", b["hx"], ".3f")
    r.kv("fittings", b["fit"], ".3f")
    r.kv(f"pipe friction, {L_pipe:.0f} m of pipe", fr, ".3f")
    r.kv("sum without the throttle", unthrottled, ".3f")
    r.kv("pump head, Chapter 22 A-422", H_PUMP, ".3f")
    r.kv("left for a throttling valve", thr, ".3f")
    r.kv("share of pump head throttled", thr / H_PUMP, ".3f")
    Kthr = thr / (b["v"] ** 2 / (2 * m.G))
    r.kv("K of that valve", Kthr, ".2f")
    r.line("friction per metre of pipe:")
    r.kv("  per metre", pipe_fric_per_m, ".5f", "m/m")
    r.kv("pipe length that alone carries 1 m of head", 1 / pipe_fric_per_m, ".1f", "m")
    r.save(c.out("l_e_loss"))
    return dict(b=b, thr=thr, unthrottled=unthrottled, Kthr=Kthr, L=L_pipe)


def system():
    r = Report()
    b = budget()
    L = c.PIPE["L_total_m"]
    pf = b["f"] / D * b["v"] ** 2 / (2 * m.G) * L
    unthr = b["core"] + b["hx"] + b["fit"] + pf
    thr = H_PUMP - unthr
    K_unthr = unthr / Q_D ** 2
    K_thr = thr / Q_D ** 2
    K_tot = H_PUMP / Q_D ** 2
    H0 = c.PUMP["shutoff_head_ratio"] * H_PUMP
    a = (H0 - H_PUMP) / Q_D ** 2
    r.line("WE 48-3 (part 1): system curve H = K Q^2 and the pump curve H = H0 - a Q^2")
    r.kv("K unthrottled", K_unthr, ".2f", "m/(m3/s)^2")
    r.kv("K of the throttle", K_thr, ".2f", "m/(m3/s)^2")
    r.kv("K total at the benchmark flow", K_tot, ".2f", "m/(m3/s)^2")
    r.kv("pump shut-off head H0", H0, ".2f", "m")
    r.kv("pump coefficient a", a, ".2f", "m/(m3/s)^2")
    Qop, Hop = m.operating_point(H0, a, 0.0, K_tot)
    r.kv("operating point Q", Qop, ".5f", "m3/s")
    r.kv("  = benchmark flow? Q/Q_design", Qop / Q_D, ".5f")
    r.kv("operating head", Hop, ".3f", "m")
    r.line()
    r.line("Q/Q_d   Q m3/h   H_system m   H_pump m   (system curve, pump curve)")
    for f in (0.0, 0.25, 0.5, 0.75, 1.0, 1.1, 1.25):
        Q = f * Q_D
        r.line(f"{f:5.2f}   {Q*3600:7.1f}   {K_tot*Q*Q:9.2f}   {m.pump_head(Q, H0, a):8.2f}")
    r.line()
    r.line("What moves the operating point")
    r.line("case                         Q m3/h   H m    Q/Q_d")
    cases = []
    cases.append(("design", K_tot))
    cases.append(("throttle closed to K x 1.5", K_unthr + 1.5 * K_thr))
    cases.append(("throttle fully open", K_unthr))
    cases.append(("exchanger fouled, dp x 1.3", K_tot + 0.3 * b["hx"] / Q_D ** 2))
    cases.append(("exchanger plugged 50% (dp x4)", K_tot + 3 * b["hx"] / Q_D ** 2))
    for nm, K in cases:
        Q, H = m.operating_point(H0, a, 0.0, K)
        r.line(f"{nm:28s} {Q*3600:7.1f}  {H:5.2f}   {Q/Q_D:6.3f}")
    r.line()
    r.line("Two identical pumps in parallel (each H0 - a q^2) on the same system")
    n = c.PUMP["parallel_units"]
    Q1, H1 = m.operating_point(H0, a, 0.0, K_tot)
    Q2, H2 = m.operating_point_parallel(H0, a, n, 0.0, K_tot)
    r.kv("one pump alone: Q, H", f"{Q1*3600:.1f} m3/h, {H1:.2f} m")
    r.kv("two pumps: total Q, H", f"{Q2*3600:.1f} m3/h, {H2:.2f} m")
    r.kv("flow gain of the second pump", Q2 / Q1 - 1, ".4f")
    r.kv("each pump then carries", Q2 / n * 3600, ".1f", "m3/h")
    r.kv("check: curve flow of n pumps at H", m.parallel_curve_Q(H2, H0, a, n) * 3600, ".1f", "m3/h")
    r.save(c.out("l_e_system"))
    return dict(H0=H0, a=a, K_tot=K_tot, K_unthr=K_unthr, K_thr=K_thr, b=b)


def pump():
    r = Report()
    S = system()
    H0, a, K_tot, K_unthr = S["H0"], S["a"], S["K_tot"], S["K_unthr"]
    eta0 = float(c.PUMP22["efficiency"])
    r.line("WE 48-3 (part 2): affinity laws and the cost of throttling")
    P_d = m.hydraulic_power(RHO, Q_D, H_PUMP) / eta0
    r.kv("hydraulic power rho g Q H", m.hydraulic_power(RHO, Q_D, H_PUMP) / 1e3, ".2f", "kW")
    r.kv("shaft power / efficiency 0.80", P_d / 1e3, ".2f", "kW")
    r.line()
    r.line("flow reduced to a fraction by (a) throttling, (b) speed, valve open (eff 0.80)")
    r.line("Q/Q_d  throttle: H m   shaft kW | speed n/n_d  H m   shaft kW  saving")
    for f in (1.0, 0.9, 0.8, 0.7, 0.5):
        Q = f * Q_D
        # throttle: pump on its own curve at this flow
        Hp = m.pump_head(Q, H0, a)
        Pt = m.hydraulic_power(RHO, Q, Hp) / eta0
        # speed: system curve passes (Q, K_tot Q^2); pump similarity H0 n^2 - a Q^2
        n = math.sqrt((K_unthr + a) * Q * Q / H0)
        Hs = K_unthr * Q * Q
        Ps = m.hydraulic_power(RHO, Q, Hs) / eta0
        r.line(f"{f:5.2f}  {Hp:12.2f}  {Pt/1e3:8.1f} | {n:11.3f}  {Hs:6.2f}  {Ps/1e3:8.1f}  {1-Ps/Pt:6.3f}")
    r.line()
    r.line("affinity check: n x 0.7 on the design point of the pump")
    Q2, H2, P2 = m.affinity(Q_D, H_PUMP, P_d, 0.7)
    r.kv("Q, H, P at 0.7 n", f"{Q2*3600:.1f} m3/h, {H2:.2f} m, {P2/1e3:.1f} kW")
    r.kv("ratios 0.7, 0.49, 0.343", f"{0.7:.3f}, {0.49:.3f}, {0.343:.3f}")
    r.line()
    r.line("Energy carried to the water per year at the design flow (teaching)")
    hours = 8760.0
    r.kv("shaft energy, 8760 h", P_d * hours / 1e6, ".1f", "MWh")
    thr = H_PUMP - S["b"]["core"] - S["b"]["hx"] - S["b"]["fit"] - budget()["f"] / D * budget()["v"] ** 2 / (2 * m.G) * c.PIPE["L_total_m"]
    r.kv("part spent in the throttle", thr / H_PUMP, ".3f")
    r.kv("= energy per year", P_d * hours * thr / H_PUMP / 1e6, ".1f", "MWh")
    r.save(c.out("l_e_pump"))


def npsh():
    r = Report()
    pump_head_loss = budget()
    Qd = Q_D
    r.line("WE 48-3 (part 3): net positive suction head")
    # vapour pressure: IF97 region 4 (book coefficients) against a
    # Clausius-Clapeyron line fitted to the book's 97..128 degC table
    Ts, ps = c._SAT["T_C"], c._SAT["p_bar"]
    err = [c.psat(T) / (p * 1e5) - 1.0 for T, p in zip(Ts, ps)]
    r.line("Vapour pressure: the IF97 equation against the book's own table")
    r.kv("table rows compared (water22)", len(Ts), "d")
    r.kv("largest |IF97 / table - 1|", max(abs(e) for e in err), ".2e")
    r.kv("fit lnp = A - B/T, A", c._VP_A, ".4f")
    r.kv("fit B", c._VP_B, ".1f", "K")
    fit_err = [c.psat_cc(T) / (p * 1e5) - 1.0 for T, p in zip(Ts, ps)]
    r.kv("largest |fit / table - 1| inside the table", max(abs(e) for e in fit_err), ".2e")
    r.line("outside the table: fit against IF97 (the fit overestimates):")
    r.line("   T C    IF97 kPa   fit kPa   fit / IF97 - 1")
    for T in (38.0, 40.0, 46.7, 60.0, 80.0, 100.0):
        r.line(f"  {T:5.1f}  {c.psat(T)/1e3:8.3f}  {c.psat_cc(T)/1e3:8.3f}   {c.psat_cc(T)/c.psat(T)-1:+.4f}")
    r.line()
    # suction side: pump below the pool bottom; the water arrives from the
    # core exit through decay tank and pipe (core dp and suction friction)
    SUC = c.r("suction")
    z_pump = c.CORE_TOP + SUC["pump_below_core_top_m"]   # suction centre-line below the surface, m
    h_core = pump_head_loss["core"]
    h_suct_pipe = pump_head_loss["f"] / D * pump_head_loss["v"] ** 2 / (2 * m.G) * SUC["L_m"]
    h_suct_fit = SUC["K"] * pump_head_loss["v"] ** 2 / (2 * m.G)   # K = 4 on the suction side
    r.line("Suction side: the pump is 3 m below the core top, pool surface at atmosphere")
    r.kv("depth of pump suction below surface", z_pump, ".2f", "m")
    r.kv("core loss before the pump", h_core, ".3f", "m")
    r.kv("suction pipe 20 m + fittings K=4", h_suct_pipe + h_suct_fit, ".3f", "m")
    hl = h_core + h_suct_pipe + h_suct_fit
    r.line("T pool   p_v kPa   NPSHa m   NPSHr m   margin m   NPSHa/NPSHr")
    NR = m.npsh_required(c.PUMP["NPSHr_design_m"], Qd, Qd, c.PUMP["NPSHr_exp"])
    for T in (38.0, 47.0, 60.0, 80.0, 100.0, 110.0):
        rho = c.water(min(T, 100.0), "rho")
        pv = c.psat(T)
        na = m.npsh_available(m.P_ATM, rho, z_pump, pv, hl)
        r.line(f"{T:6.1f}   {pv/1e3:7.2f}   {na:7.2f}   {NR:7.2f}   {na-NR:8.2f}   {na/NR:8.2f}")
    r.line()
    T = 47.0
    rho = c.water(T, "rho")
    pv = c.psat(T)
    r.line("At 47 C: how far can the level or the flow move?")
    r.line("pool level lowered by x m (suction depth shrinks):")
    for x in (0.0, 2.0, 5.0, 8.0, 10.0):
        na = m.npsh_available(m.P_ATM, rho, z_pump - x, pv, hl)
        r.line(f"   x {x:4.1f} m   NPSHa {na:6.2f} m   NPSHa - NPSHr {na-NR:6.2f} m")
    r.line("flow raised, NPSHr ~ Q^2 and the suction loss ~ Q^2:")
    for f in (1.0, 1.2, 1.5, 2.0):
        na = m.npsh_available(m.P_ATM, rho, z_pump, pv, hl * f * f)
        nr = m.npsh_required(c.PUMP["NPSHr_design_m"], f * Qd, Qd, c.PUMP["NPSHr_exp"])
        r.line(f"   Q x {f:3.1f}   NPSHa {na:6.2f}   NPSHr {nr:6.2f}   margin {na-nr:6.2f} m")
    # temperature at which the margin vanishes (solve)
    def marg(Tx):
        return m.npsh_available(m.P_ATM, c.water(min(Tx, 100.0), "rho"), z_pump, c.psat(Tx), hl) - NR
    Tz = optimize.brentq(marg, 40.0, 140.0)
    r.kv("water temperature where margin = 0", Tz, ".1f", "C")
    r.kv("saturation pressure there", c.psat(Tz) / 1e3, ".1f", "kPa")
    r.save(c.out("l_e_npsh"))
    return dict(hl=hl, NR=NR, z_pump=z_pump)


def hammer():
    r = Report()
    H = c.HAM
    E_PIPE = c.E_PIPE_GPA
    a = m.wave_speed(H["K_water_GPa"] * 1e9, RHO, D, E_PIPE * 1e9, H["wall_mm"] / 1e3)
    a_rigid = math.sqrt(H["K_water_GPa"] * 1e9 / RHO)
    v = Q_D / A_P                     # the pipe speed of the loop
    L = H["L_pipe_m"]
    tc = H["closure_time_s"]
    r.line("Pressure waves in the main pipe")
    r.kv("pipe steel E, materials24.ss304l, tag " + c.E_PIPE_TAG, E_PIPE, ".0f", "GPa")
    r.kv("speed of sound in free water", a_rigid, ".1f", "m/s")
    r.kv("K D /(E e)", H["K_water_GPa"] * 1e9 * D / (E_PIPE * 1e9 * H["wall_mm"] / 1e3), ".4f")
    r.kv("wave speed in the pipe a", a, ".1f", "m/s")
    r.kv("a / free-water speed", a / a_rigid, ".4f")
    r.kv("water speed before closure", v, ".2f", "m/s")
    r.kv("round trip time 2L/a (L = 40 m)", m.critical_closure_time(L, a), ".4f", "s")
    dp_j = m.joukowsky(RHO, a, v)
    r.kv("sudden closure rho a dv", dp_j / 1e6, ".3f", "MPa")
    r.kv("  in bar", dp_j / 1e5, ".1f")
    r.kv("  as metres of water", dp_j / (RHO * m.G), ".0f")
    r.kv("closure time", tc, ".2f", "s")
    dp_m = 2.0 * RHO * L * v / tc     # peak at the end of the first round trip
    r.kv("slow closure, peak 2 rho L dv / t_c", dp_m / 1e3, ".2f", "kPa")
    r.kv("slow closure, mean rho L dv / t_c (rigid column)", dp_m / 2e3, ".2f", "kPa")
    r.kv("slow / sudden", dp_m / dp_j, ".4f")
    r.line()
    r.line("closure time t_c   2 rho L dv/t_c kPa     peak kPa")
    for t in (0.02, 0.05, 0.071, 0.2, 0.5, 1.0, 2.0, 10.0):
        slow = 2.0 * RHO * L * v / t
        used = min(slow, dp_j)
        r.line(f"{t:12.3f}   {slow/1e3:18.1f}   {used/1e3:14.1f}")
    r.line("(linear stop of the speed, no friction: the two laws meet at t_c = 2L/a)")
    r.line()
    r.line("effect of a thinner or thicker wall on a (D = 0.30 m):")
    for e in (3.0, 6.0, 12.0, 24.0):
        aa = m.wave_speed(H["K_water_GPa"] * 1e9, RHO, D, E_PIPE * 1e9, e / 1e3)
        r.line(f"   e {e:5.1f} mm   a {aa:7.1f} m/s   rho a dv {RHO*aa*v/1e6:6.3f} MPa")
    r.line("compare with the static pressure at the core inlet:")
    r.kv("benchmark inlet pressure above atmosphere", (c.P_IN_BAR * 1e5 - m.P_ATM) / 1e3, ".1f", "kPa")
    r.kv("sudden surge / that overpressure", dp_j / (c.P_IN_BAR * 1e5 - m.P_ATM), ".1f")
    r.save(c.out("l_e_hammer"))
    return dict(a=a, dp_j=dp_j, dp_m=dp_m, v=v)


def meas():
    r = Report()
    O = c.ORI
    d = O["beta"] * D
    Qd = Q_D
    Cd = O["Cd"]
    dp = (Qd / (Cd * m.area_circle(d))) ** 2 * RHO * (1 - O["beta"] ** 4) / 2
    r.line("Orifice meter in the main pipe")
    r.kv("beta = d / D, d", f"{O['beta']:.2f}, {d*1e3:.1f} mm")
    r.kv("discharge coefficient (assumed)", Cd, ".3f")
    r.kv("orifice differential at 1000 m3/h", dp / 1e3, ".2f", "kPa")
    r.kv("  as metres of water", dp / (RHO * m.G), ".3f")
    Qchk = m.orifice_flow(Cd, d, D, dp, RHO)
    r.kv("flow back from that differential", Qchk * 3600, ".2f", "m3/h")
    r.kv("speed in the throat", Qd / m.area_circle(d), ".2f", "m/s")
    r.kv("throat Reynolds number", RHO * Qd / m.area_circle(d) * d / MU, ".3g")
    r.line()
    r.line("flow against differential (the square root law)")
    r.line("dp / dp_design   Q / Q_design   dp kPa")
    for f in (1.0, 0.5, 0.25, 0.1, 0.01):
        r.line(f"{f:12.2f}   {math.sqrt(f):12.3f}   {f*dp/1e3:8.3f}")
    u = m.orifice_unc(O["dp_unc_rel"], O["Cd_unc_rel"], O["density_unc_rel"], O["d_unc_rel"], O["beta"])
    r.line()
    r.line("Relative uncertainty of the flow from its inputs (assumed)")
    for nm, val, w in (("Cd", O["Cd_unc_rel"], 1.0), ("d, 2/(1-beta^4)", O["d_unc_rel"], m.orifice_d_power(O["beta"])),
                       ("dp (square root)", O["dp_unc_rel"], 0.5), ("rho (square root)", O["density_unc_rel"], 0.5)):
        r.line(f"   {nm:18s} input {val:.4f}  x {w:3.1f}  -> {w*val:.5f}")
    r.kv("root-sum-square", u, ".5f")
    r.kv("= flow uncertainty at 1000 m3/h", u * 1000.0, ".1f", "m3/h")
    # reading error at low flow: dp uncertainty fixed ABSOLUTE
    r.line("same absolute dp uncertainty (0.5 % of design dp) at low flow:")
    for f in (1.0, 0.5, 0.25, 0.1):
        rel = 0.5 * (O["dp_unc_rel"] / (f * f))
        r.line(f"   Q/Q_d {f:4.2f}   dp error {O['dp_unc_rel']/(f*f)*100:6.2f} %  -> Q error {rel*100:6.2f} %")
    # heat-balance flow
    rho = c.water(c.T_IN, "rho")
    sP, sT = 0.02, 0.05
    dT = c.P_NOM / (rho * Qd * c.water(42.3, "cp"))
    rel_cal = math.sqrt(sP ** 2 + (math.sqrt(2) * sT / dT) ** 2)
    r.line()
    r.line("Flow from the heat balance Q = P/(rho cp dT); assumed")
    r.line("sigma_P 2 %, sigma_T 0.05 K for each of the two thermometers")
    r.kv("dT at the design flow", dT, ".3f", "K")
    r.kv("relative uncertainty of dT", math.sqrt(2) * sT / dT, ".4f")
    r.kv("relative uncertainty of Q", rel_cal, ".4f")
    comb = 1.0 / math.sqrt(1 / u ** 2 + 1 / rel_cal ** 2)
    r.kv("both combined (inverse variance)", comb, ".4f")
    r.kv("uncertainty of the DIFFERENCE of the two ways", math.sqrt(u ** 2 + rel_cal ** 2), ".4f")
    r.save(c.out("l_e_meas"))
    return dict(dp=dp, u=u, rel_cal=rel_cal)


if __name__ == "__main__":
    loss()
    system()
    pump()
    npsh()
    hammer()
    meas()
    print("wrote l_e_*.txt")
