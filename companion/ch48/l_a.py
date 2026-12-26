r"""Chapter 48: the puzzle rig, one litre round the loop, and the comparisons
between chapters (rewrite of 2026-12-24).

  puzzle()    pump of the training loop moved up 4 m; one cause at a time
  litre()     head, pressure, temperature and transit time station by station
  flows()     the four coolant flows quoted in the book
  clocks()    the flow time constants quoted in the book, one definition each
  coupled()   rotor, flywheel and loop water together
  element()   force of the water on one fuel element, two ways
  boiloff()   Chapter 36's route and this chapter's, term by term
  three_clocks()  to 100 C | boil-off by decay heat | evaporation, no make-up
  breaker()   one-dimensional siphon-break model of Bae et al. (2014) against
              the experiment points of their Figure 3
  fig_data()  CSV files for diagrams/ch48-*

Outputs expected/l_a_*.txt.  No limit, set point or adequacy statement."""
from __future__ import annotations

import csv
import functools
import math
import os

import numpy as np
from scipy import optimize

import common as c
import l_d
import l_e
import l_f
import l_g
from common import m
from common import Report as _Report


class Report(_Report):
    """The book's report with long lines cut at 78 columns, never lost."""
    def line(self, *part):
        for t in part or ("",):
            while len(t) > 78:
                k = t.rfind(" ", 0, 78)
                super().line(t[:k])
                t = "      " + t[k + 1:]
            super().line(t)


RIG = c.r("puzzle_rig")
SUC = c.r("suction")
G = m.G


# --------------------------------------------------------------- the puzzle
def rig_npsh(T, z, L, q=1.0):
    """(NPSHa, suction loss, speed, atmospheric term) of the training loop."""
    D, K = RIG["D_m"], RIG["K_suction"]
    Q = q * RIG["flow_m3_h"] / 3600.0
    rho, mu = c.water(T, "rho"), c.water(T, "mu")
    v = Q / m.area_circle(D)
    f = m.friction_colebrook(rho * v * D / mu, RIG["roughness_mm"] / 1e3 / D)
    h = m.head_loss(f, L, D, K, v)
    atm = (m.P_ATM - c.psat(T)) / (rho * G)
    return atm + z - h, h, v, atm


def puzzle():
    r = Report()
    T, L = RIG["T_C"], RIG["L_suction_m"]
    z0, dz, need = RIG["z_before_m"], RIG["floor_m"], RIG["NPSHr_m"]
    z1 = z0 - dz
    cases = [("before: pump below the tank level", T, z0, L), ("after: one floor higher", T, z1, L),
             ("after, but cold water", RIG["T_cold_C"], z1, L), ("after, but a short pipe", T, z1, RIG["L_short_m"]),
             ("before, but cold water", RIG["T_cold_C"], z0, L), ("before, but a short pipe", T, z0, RIG["L_short_m"])]
    r.line("Training loop: open warm tank, long suction pipe; pump moved up one floor")
    r.kv("flow, speed", f"{RIG['flow_m3_h']:.0f} m3/h, {rig_npsh(T, z0, L)[2]:.2f} m/s")
    r.kv("NPSH required (c)", need, ".1f", "m")
    r.line("case                                  p-p_v m   z m   loss m  NPSHa m  -required")
    out = {}
    for name, t, z, ll in cases:
        a, h, _, atm = rig_npsh(t, z, ll)
        out[name] = a
        r.line(f"{name:36s} {atm:8.2f}  {z:+5.1f}  {h:6.2f}  {a:7.2f}  {a - need:+7.2f}")
    fn = lambda q: rig_npsh(T, z1, L, q)[0] - need * q * q
    q = optimize.brentq(fn, 0.2, 1.5)
    r.kv("after: flow at which available = required", q, ".3f")
    r.line("the loop returns to the same tank: total static head is zero before and after,")
    r.line("so the pump curve and the loop curve do not move; with no vapour the flow is equal")
    r.line("NOT given by this model: how much the flow falls once vapour forms")
    r.line()
    r.kv("pump moved: temperature at which available = required",
         optimize.brentq(lambda t: rig_npsh(t, z1, L)[0] - need, 30.0, 90.0), ".1f", "C")
    r.kv("pump moved, 70 C: suction pipe at which available = required",
         optimize.brentq(lambda ll: rig_npsh(T, z1, ll)[0] - need, 1.0, L), ".1f", "m")
    r.line("one assumed number changed at a time (available - required, m):")
    r.line("change                        before   after   after,cold  after,short pipe")
    S = c.r("puzzle_sensitivity")
    dN, dl, dT = S["NPSHr_pm_m"], S["loss_pm_rel"], S["T_pm_K"]

    def four(need_, kl, T_):
        o = []
        for t, z, ll in ((T_, z0, L), (T_, z1, L), (RIG["T_cold_C"], z1, L), (T_, z1, RIG["L_short_m"])):
            a, h, _, _ = rig_npsh(t, z, ll)
            o.append(a + h - kl * h - need_)
        return o
    sens = {}
    for name, x in (("as stated", (need, 1.0, T)), (f"required {need - dN:.0f} m", (need - dN, 1.0, T)),
                    (f"required {need + dN:.0f} m", (need + dN, 1.0, T)), ("pipe loss -25 %", (need, 1 - dl, T)),
                    ("pipe loss +25 %", (need, 1 + dl, T)), (f"water {T - dT:.0f} C", (need, 1.0, T - dT)),
                    (f"water {T + dT:.0f} C", (need, 1.0, T + dT))):
        sens[name] = o = four(*x)
        r.line(f"{name:28s} {o[0]:+7.2f} {o[1]:+7.2f}   {o[2]:+7.2f}     {o[3]:+7.2f}")
    combos = [(n_, k_, t_, four(n_, k_, t_)) for n_ in (need - dN, need, need + dN) for k_ in (1 - dl, 1, 1 + dl) for t_ in (T - dT, T, T + dT)]
    r.line("all 27 combinations: how many keep each verdict")
    r.kv("before above the line", sum(o[0] > 0 for *_, o in combos), "d")
    r.kv("after below the line", sum(o[1] < 0 for *_, o in combos), "d")
    r.kv("  of the 18 with required head 4 m or more", sum(o[1] < 0 for n_, _, _, o in combos if n_ >= need), "d")
    r.kv("after, cold water: above", sum(o[2] > 0 for *_, o in combos), "d")
    r.kv("after, short pipe: above", sum(o[3] > 0 for *_, o in combos), "d")
    r.save(c.out("l_a_puzzle"))
    return dict(cases=out, q=q)


# ----------------------------------------------------- one litre round the loop
def litre():
    r = Report()
    b = l_e.budget()
    dyn = b["v"] ** 2 / (2 * G)
    hs = b["f"] / l_e.D * dyn * SUC["L_m"] + SUC["K"] * dyn
    pipe = b["f"] / l_e.D * dyn * c.PIPE["L_total_m"]
    total = b["core"] + b["hx"] + b["fit"] + pipe
    thr = l_e.H_PUMP - total
    rest = total - b["core"] - b["hx"] - hs
    zp = c.CORE_TOP + SUC["pump_below_core_top_m"]
    rho = l_e.RHO
    r.line("Head along the loop (m of water, zero at the pool surface)")
    H, rows = 0.0, [("pool", 0.0)]
    for name, d in (("core", -b["core"]), ("suction pipe", -hs), ("pump", l_e.H_PUMP),
                    ("exchanger", -b["hx"]), ("throttle valve", -thr), ("return pipe and fittings", -rest)):
        H += d
        rows.append((name, H))
        r.line(f"   after {name:26s} change {d:+8.3f}   head {H:+8.3f}")
    r.kv("suction pipe loss", hs, ".3f", "m")
    r.kv("pump below the surface", zp, ".1f", "m")
    p_in = m.P_ATM + rho * G * (zp + rows[2][1])
    r.kv("total pressure at the pump inlet", p_in / 1e3, ".1f", "kPa abs")
    r.kv("velocity head in the pipe", dyn, ".3f", "m")
    r.kv("static pressure at the pump inlet (what a wall gauge reads)", (p_in - rho * G * dyn) / 1e3, ".1f", "kPa abs")
    r.kv("total pressure at the pump outlet", (p_in + rho * G * l_e.H_PUMP) / 1e3, ".1f", "kPa abs")
    r.line()
    vol = l_e.A_P * c.PIPE["L_total_m"]
    r.kv("water in 100 m of pipe", vol, ".2f", "m3")
    r.kv("time in the pipe", vol / c.Q_TOT, ".1f", "s")
    r.kv("time in a 60 s delay tank, volume", c.N16T["decay_tank_hold_s"] * c.Q_TOT, ".2f", "m3")
    r.kv("mean time in the pool V/Q", c.V_POOL / c.Q_TOT, ".0f", "s")
    r.kv("pipe water / pool water", vol / c.V_POOL, ".3f")
    r.save(c.out("l_a_litre"))
    return dict(rows=rows, hs=hs, thr=thr, p_in=p_in, zp=zp, rest=rest, pipe=pipe, b=b)


# ---------------------------------------------------------------- four flows
def flows():
    r = Report()
    rho, cp = c.water(c.T_IN, "rho"), c.water(42.3, "cp")
    byp = float(c.ch20("bypass_fraction"))
    rows = [("loop, whole flow (benchmark)", c.Q_TOT * 3600), ("Chapter 20, all fuel channels", c.Q_TOT * 3600 * (1 - byp)),
            ("Chapter 19, 551 equal channels", c.P_NOM / (rho * cp * c.H19_RISE) * 3600), ("Chapter 32, benchmark channel speed", 855.9)]
    r.line("Four coolant flows for one core: what each one counts")
    r.line("flow                                 m3/h     kg/s   share   rise at 10 MW K")
    for n, q in rows:
        w = rho * q / 3600
        r.line(f"{n:36s} {q:7.1f}  {w:7.2f}  {q/(c.Q_TOT*3600):6.3f}  {c.P_NOM/(w*cp):8.3f}")
    r.save(c.out("l_a_flows"))


# --------------------------------------------------------------- time constants
def clocks():
    r = Report()
    la = float(c.PUMP22["loop_L_over_A_per_m"])
    tau = m.tau_from_inertia(l_f.I_ROT + l_f.I_FLY, l_f.OMEGA0, l_f.P_SHAFT)
    H = float(c.PUMP22["head_m"])
    r.line("Time constants of the flow in this book: one line, one definition")
    r.kv("rotor with flywheel, hyperbolic (22, 36, 37, 48)", tau, ".2f", "s")
    r.kv("rotor alone, hyperbolic (22)", m.tau_from_inertia(l_f.I_ROT, l_f.OMEGA0, l_f.P_SHAFT), ".3f", "s")
    r.kv("loop water, small change (22): (L/A)W/(2 dp)", la * c.Q_TOT / (2 * G * H), ".3f", "s")
    r.kv("loop water, pump off at once, half flow: twice that", la * c.Q_TOT / (G * H), ".3f", "s")
    own = c.PIPE["L_total_m"] / l_e.A_P
    r.kv("L/A of Chapter 22, as metres of our 0.30 m pipe", la * l_e.A_P, ".1f", "m")
    r.kv("L/A of our own 100 m of pipe", own, ".0f", "1/m")
    r.kv("loop water of our 100 m, pump off at once, half flow", own * c.Q_TOT / (G * H), ".3f", "s")
    r.line("benchmark coastdowns, exponential, given and not computed: 1 s and 25 s")
    r.save(c.out("l_a_clocks"))
    return tau


def coupled(I, t_end=120.0, dt=2e-3, water=True, la=None):
    """Rotor speed n and flow w (both relative): torque = rho g Q H/(eta omega),
    pump curve H = H0 n^2 - a Q^2, loop water inertia L/A."""
    H0 = c.PUMP["shutoff_head_ratio"] * l_e.H_PUMP
    a = (H0 - l_e.H_PUMP) / c.Q_TOT ** 2
    Kt = l_e.H_PUMP / c.Q_TOT ** 2
    la = float(c.PUMP22["loop_L_over_A_per_m"]) if la is None else la
    eta, om, Q0 = float(c.PUMP22["efficiency"]), l_f.OMEGA0, c.Q_TOT
    if not water:
        la = 1e-9

    def f(n, w):
        Q = w * Q0
        H = H0 * n * n - a * Q * Q
        dn = -(l_e.RHO * G * Q * max(H, 0.0) / (eta * n * om)) / (I * om)
        dw = G * (H - Kt * Q * Q) / (la * Q0)
        return dn, dw
    n, w, t, out = 1.0, 1.0, 0.0, [(0.0, 1.0, 1.0)]
    while t < t_end - 1e-9:
        k1 = f(n, w); k2 = f(n + dt/2*k1[0], w + dt/2*k1[1]); k3 = f(n + dt/2*k2[0], w + dt/2*k2[1]); k4 = f(n + dt*k3[0], w + dt*k3[1])
        n += dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); w += dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); t += dt
        out.append((t, n, w))
    return out


def inertia():
    r = Report()
    tau = clocks()
    r.line("Rotor, flywheel and loop water together (pump curve scaled with speed^2)")
    r.line("t s     closed 1/(1+t/tau)   speed   flow | rotor alone: speed  flow")
    A = coupled(l_f.I_ROT + l_f.I_FLY)
    B = coupled(l_f.I_ROT)
    at = lambda X, t: X[int(round(t / 2e-3))]
    for t in (0.5, 1, 2, 5, 10, 20, 60, 120):
        x, y = at(A, t), at(B, t)
        r.line(f"{t:6.1f}  {1/(1+t/tau):10.4f}   {x[1]:12.4f}  {x[2]:7.4f} | {y[1]:10.4f} {y[2]:7.4f}")
    half = lambda X: next(t for t, n, w in X if w <= 0.5)
    r.kv("half flow, flywheel + water", half(A), ".2f", "s")
    r.kv("half flow, rotor alone + water", half(B), ".2f", "s")
    own = c.PIPE["L_total_m"] / l_e.A_P
    A2, B2 = coupled(l_f.I_ROT + l_f.I_FLY, la=own), coupled(l_f.I_ROT, la=own)
    r.line("the same with the water of our own 100 m of pipe (L/A 1415 per m)")
    r.kv("half flow, flywheel + water", half(A2), ".2f", "s")
    r.kv("half flow, rotor alone + water", half(B2), ".2f", "s")
    r.kv("flow after 1 s, rotor alone + water", at(B2, 1)[2], ".4f")
    r.save(c.out("l_a_inertia"))
    return A2, B2


# --------------------------------------------------------------- element force
def element():
    r = Report()
    dp, fr = float(c.ch20("dp_core_Pa")), float(c.ch20("dp_friction_channel_Pa"))
    v = float(c.ch20("v_channel_m_s"))
    q = c.H20["q_std_element_m3_h"]
    q = q if not isinstance(q, dict) else q["value"]
    A = q / 3600 / v
    es = c.data.reg("hrr.element_size")
    r.line("Force of the downward flow on one standard element")
    r.kv("wall friction of the channels: dp_friction x flow area", fr * A, ".1f", "N")
    Ab = 0.076 * 0.0805
    r.kv("element box 76 x 80.5 mm", str(es))
    r.kv("whole element: core dp x box area", dp * Ab, ".1f", "N")
    r.kv("  = weight of", dp * Ab / G, ".1f", "kg")
    r.save(c.out("l_a_element"))


# -------------------------------------------------------------------- boil-off
def boiloff():
    r = Report()
    rho, cp = c.water(c.T_POOL0, "rho"), c.water(c.T_POOL0, "cp")
    r100, h = c.water(100.0, "rho"), c.hfg_100()
    M = rho * c.V_POOL
    r.line("The full pool with no heat removal: Chapter 36 route, one cycle and ten")
    r.kv("water mass", M / 1e3, ".1f", "t")
    r.kv("heat 38 to 100 C", M * cp * 62 / 1e9, ".1f", "GJ")
    r.kv("boil one metre: rho(100) x 24 m2 x h_fg", r100 * c.A_SURF * h / 1e9, ".1f", "GJ")
    ncyc = int(c.data.reg("ch22.storage")["cycles_in_core"])
    for n in (1, ncyc):
        t = optimize.brentq(lambda s: c.decay_energy(s, n) - M * cp * 62, 1e3, 1e10)
        r.kv(f"{n} cycle(s): days to 100 C", t / 86400, ".1f")
        for lab, y in (("3 a", 3 * 3.156e7), ("317 a", 1e10)):
            r.kv(f"   decay energy to {lab}", c.decay_energy(y, n) / 1e9, ".1f", "GJ")
    r.line("one day after shutdown: decay power against the heat evaporation takes")
    for T in (38.0, 50.0, 60.0, 80.0):
        _, P = c.evap_power(T)
        r.line(f"   {T:5.0f} C  evaporation {P/1e3:6.1f} kW")
    for n in (1, ncyc):
        r.line(f"   {n} cycle(s): 1 d {c.decay_ratio(86400.0, n)*c.P_NOM/1e3:5.1f} kW, 1 wk {c.decay_ratio(7*86400.0, n)*c.P_NOM/1e3:5.1f} kW")
    # warmest temperature of an unattended full pool; ONE loss law at a time
    rack = c.rack_power()
    UA = float(c.POOL["UA_kW_K"]) * 1e3
    r.kv("rack of spent elements (Chapter 22)", rack / 1e3, ".2f", "kW")
    r.line("warmest water: evaporation ALONE (25 C, 50 % air) | the LUMPED 0.8 kW/K of A-421 above 38 C")
    for lab, n, add in (("1 cycle", 1, 0.0), (f"{ncyc} cycles", ncyc, 0.0), (f"{ncyc} cycles + rack", ncyc, rack)):
        a = _warmest(n, add, lambda T: _EV(T)[1] * c.A_SURF, M * cp)
        b = _warmest(n, add, lambda T: UA * (T - 38.0), M * cp)
        r.line(f"   {lab:18s} {a[0]:5.1f} C after {a[1]:4.1f} d | {b[0]:5.1f} C after {b[1]:4.1f} d")
    r.line("(evaporation is INSIDE the lumped coefficient; the two are never added)")
    r.save(c.out("l_a_boiloff"))


_TG = [5.0 + 0.5 * i for i in range(189)]                       # 5 ... 99 C
_QG = [c.evap_flux(T) for T in _TG]
_LG = [c.hfg_evap(T) for T in _TG]


def _EV(T):
    """(kg/(m2 s), W/m2) of evaporation, from a fine table of common.evap_flux."""
    q = float(np.interp(T, _TG, _QG))
    return q, q * float(np.interp(T, _TG, _LG))


@functools.lru_cache(maxsize=None)
def _decay_table(n):
    ts = np.logspace(0.0, 10.0, 401)
    return np.log(ts), np.array([c.decay_ratio(t, n) for t in ts]) * c.P_NOM


def _decay_W(t, n):
    a, b = _decay_table(n)
    return float(np.interp(math.log(max(t, 1.0)), a, b))


def _warmest(n, add, loss, Mcp, dt=600.0, days=60):
    T, t, best = 38.0, 1.0, (38.0, 0.0)
    while t < days * 86400:
        T += dt * (_decay_W(t + dt / 2, n) + add - loss(T)) / Mcp
        t += dt
        if T > best[0]:
            best = (T, t / 86400)
    return best


YEAR = 365.25 * 86400


def dry_out(n, mode, dt=0.25 * 86400):
    """Years until evaporation WITHOUT make-up brings the level from 2 m below
    normal to the core top.  mode "hall": the hall keeps the water at its own
    temperature or warmer; "film": the air heats the water only through h_air;
    "none": the air gives no heat, decay heat alone feeds the evaporation."""
    A = l_g.free_area_low()
    rho, cp = c.water(38.0, "rho"), c.water(38.0, "cp")
    V, need = c.V_POOL - 2.0 * c.A_SURF, 0.0
    need = A * (c.CORE_TOP - 2.0)
    Ta, h = c.EVAP["T_air_C"], c.EVAP["h_air_W_m2K"]
    T, t, lost = 38.0, 1.0, 0.0
    while lost < need and t < 400 * YEAR:
        q, w = _EV(T)
        q, w = max(q, 0.0), max(w, 0.0)
        P = _decay_W(t + dt / 2, n) - A * w - (h * A * (T - Ta) if mode == "film" else 0.0)
        T += dt * P / ((V - lost) * rho * cp)
        if mode == "hall":
            T = max(T, Ta)
        lost += A * q * dt / rho
        t += dt
    return (t / YEAR if lost >= need else None), T


def three_clocks():
    r = Report()
    ncyc = int(c.data.reg("ch22.storage")["cycles_in_core"])
    rho, cp = c.water(c.T_POOL0, "rho"), c.water(c.T_POOL0, "cp")
    E = rho * c.V_POOL * cp * 62
    day = lambda n: optimize.brentq(lambda s: c.decay_energy(s, n) - E, 1e3, 1e10) / 86400
    r.line("Three clocks of the pool; each answers a different question")
    r.line("(a) full pool, 38 C, to 100 C, NO heat loss:")
    r.kv("    core after one cycle", day(1), ".1f", "d")
    r.kv("    equilibrium core (Chapter 36 key)", c.ch36("grace.time_to_boiling_adiabatic.equilibrium_core"), ".1f", "d")
    r.kv(f"    core after {ncyc} cycles", day(ncyc), ".1f", "d")
    r.kv("    equilibrium core and full rack (Chapter 36 key)", c.ch36("grace.time_to_boiling_adiabatic.equilibrium_core_and_rack"), ".1f", "d")
    u = _quiet(l_g.uncover)
    r.line(f"(b) 2 m already lost, decay heat of {ncyc} cycles alone heats and boils the water to the core top:")
    r.kv("    time", u["ts"]["to uncover"] / YEAR, ".1f", "a")
    r.line("(c) same start, NO boiling, evaporation without make-up to the core top:")
    out = {}
    for n in (1, ncyc):
        for mode, lab in (("hall", "hall keeps the water at 25 C or warmer"), ("film", "air heats it through h = 3 W/(m2 K)"), ("none", "air gives no heat")):
            y, T = dry_out(n, mode)
            out[(n, mode)] = y
            r.line(f"      {n:2d} cycle(s), {lab:40s} " + ("not in 400 a" if y is None else f"{y:6.1f} a") + f"   last {T:.0f} C")
    r.line("(air 25 C, 50 % humidity all the time; free area 19 m2, as in lesson g4)")
    r.save(c.out("l_a_three"))
    return out


# ----------------------------------------------------- published siphon break
def breaker_run(D0, z1=4.0, A1=14.4, A2=0.1198, A3=0.051, z2=3.35, z3=-8.25, K02=0.5, K12=0.6, K23=4.85, dt=0.1):
    """Equations (1)-(8) of Bae et al. 2014 (homogeneous two-phase leg; the
    multiplier rho_w/rho_2phi on K23).  Returns the final pool level."""
    rw, ra, P0 = 1000.0, 1.2, 101300.0
    A0 = m.area_circle(D0)

    def res(V, hole):
        P2 = P0 + rw * G * (z1 - z2) - 0.5 * rw * V * V * (1 + K12)
        Va = math.sqrt(max(0.0, 2 * (P0 - P2) / (ra * K02))) if hole else 0.0
        al = A0 * Va / (A0 * Va + A2 * V)
        r2 = (1 - al) * rw + al * ra
        V23 = V + A0 * Va / A2
        return P2 + r2 * G * z2 - (P0 + r2 * G * z3 + 0.5 * r2 * V23 ** 2 * (K23 * rw / r2 + (A2 / A3) ** 2 - 1))
    t = 0.0
    while t < 4000:
        hole = z1 < z2
        xs = [20.0 * (1 - i / 400) for i in range(400)] + [1e-4]
        prev, V = res(xs[0], hole), None
        for x, y in zip(xs, xs[1:]):
            fy = res(y, hole)
            if prev * fy < 0:
                V = optimize.brentq(res, y, x, args=(hole,))
                break
            prev = fy
        if V is None or V < 1e-3:
            break
        z1 -= A2 * V / A1 * dt
        t += dt
    return z1


# Figure 3 divides the undershoot by z1,i, the level at the moment the hole opens,
# = z2 = 3.35 m (their Figure 2 starts at z1/z1,i = 1.19 = 4/3.35), not by the 4 m start.
Z_HOLE = 3.35
FIG3 = ((30, 0.48, 0.65), (35, 0.295, 0.45), (40, 0.23, 0.305), (45, 0.18, 0.21), (50, 0.13, 0.145), (55, 0.11, 0.10))


def breaker():
    r = Report()
    r.line("Level lost below the hole / 3.35 m, against hole diameter (pipe 0.39 m, pool 14.4 m2)")
    r.line("experiment and authors' model READ FROM the graph of Figure 3, +-0.01")
    r.line("D mm   experiment   their model   our run   run/exp   metres: exp, theirs, ours")
    rows = []
    for D, e, a in FIG3:
        u = (Z_HOLE - breaker_run(D / 1e3)) / Z_HOLE
        rows.append((D, e * Z_HOLE, a * Z_HOLE, u * Z_HOLE))
        r.line(f"{D:4d}   {e:8.3f}   {a:9.3f}   {u:8.3f}   {u/e:7.2f}   {e*Z_HOLE:6.2f} {a*Z_HOLE:6.2f} {u*Z_HOLE:6.2f}")
    r.save(c.out("l_a_breaker"))
    return rows


# -------------------------------------------------------- the published tank
def triga():
    r = Report()
    lam = math.log(2) / 7.14
    t = 143.18
    r.line("Decay tank of a 3 MW TRIGA (Hoq et al. 2018): 4.46e5 Bq/cm3 in, 143.18 s")
    for n, f in (("plug flow", math.exp(-lam * t)), ("8 equal cells", m.tanks_in_series_factor(lam, t, 8)),
                 ("one mixed tank", m.mixed_tank_factor(lam, t))):
        r.line(f"   {n:16s} factor {f:.3e}   out {4.46e5*f:.3g} Bq/cm3")
    r.line("the paper prints 0.414 Bq/cm3: its calculation is plug flow, not a measurement")
    rise = 3e6 / (0.99 * 13230 / 60 * 4180)
    r.kv("3 MW in 13230 L/min: rise", rise, ".2f", "K")
    r.save(c.out("l_a_triga"))


# ----------------------------------------------------------------- figure data
def _csv(name, head, rows):
    with open(os.path.join(c.ROOT, "diagrams", "data", f"ch48-{name}.csv"), "w", encoding="utf-8", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{x:.6g}" for x in row] for row in rows])


def fig_data():
    tau = clocks()
    A, B = inertia()
    _csv("coast", ("t", "closed", "flow", "rotor"), [(t, 1/(1+t/tau), A[i][2], B[i][2]) for i, t in ((j, A[j][0]) for j in range(0, 30001, 125))])
    H0, a = c.PUMP["shutoff_head_ratio"] * l_e.H_PUMP, (c.PUMP["shutoff_head_ratio"] - 1) * l_e.H_PUMP
    S = _quiet(l_e.system)
    nh = math.sqrt((S["K_unthr"] * c.Q_TOT ** 2 + a) * 0.25 / H0)
    q = [i * 0.02 for i in range(0, 66)]
    _csv("pump", ("q", "pump", "loop", "open", "half", "slow"),
         [(x, H0 - a*x*x, l_e.H_PUMP*x*x, S["K_unthr"]*c.Q_TOT**2*x*x, (H0-a*.25)/.25*x*x, H0*nh*nh - a*x*x) for x in q])
    s = l_d.streams()
    Lc = m.lmtd_counter(s["Th_in"], s["Th_out"], s["Tc_in"], s["Tc_out"])
    UA = l_d.DUTY / Lc
    k = UA * (1/s["Ch"] - 1/s["Cc"])
    rows = []
    for i in range(51):
        x = i / 50
        d = (s["Th_in"] - s["Tc_out"]) * math.exp(-k * x)
        d0 = s["Th_in"] - s["Tc_out"]
        qx = UA * d0 * (1 - math.exp(-k*x)) / k
        rows.append((x, s["Th_in"] - qx/s["Ch"], s["Tc_out"] - qx/s["Cc"], d))
    _csv("hx", ("x", "hot", "cold", "diff"), rows)
    _csv("psat", ("T", "p", "head"), [(T, c.psat(T)/1e3, (m.P_ATM - c.psat(T))/(c.water(max(T, 20.0), "rho")*G)) for T in range(20, 101, 2)])
    _csv("rig", ("q", "after", "before", "need"), [(x, rig_npsh(RIG["T_C"], RIG["z_before_m"]-RIG["floor_m"], RIG["L_suction_m"], x)[0],
                                                   rig_npsh(RIG["T_C"], RIG["z_before_m"], RIG["L_suction_m"], x)[0], RIG["NPSHr_m"]*x*x) for x in [0.1+0.02*i for i in range(56)]])
    _csv("break", ("D", "exp", "theirs", "ours"), breaker())
    lam = c.lam_n16()
    _csv("tank", ("t", "plug", "cells", "mixed"), [(t, math.exp(-lam*t), m.tanks_in_series_factor(lam, t, 8), 1/(1+lam*t)) for t in range(0, 121, 2)])
    ncyc = int(c.data.reg("ch22.storage")["cycles_in_core"])
    ds = [10 ** (0.05 * i) for i in range(-20, 61)]
    M = c.water(38.0, "rho") * c.V_POOL * c.water(38.0, "cp") * 62 / 1e9
    _csv("heat", ("d", "one", "ten", "need"), [(d, c.decay_energy(d*86400, 1)/1e9, c.decay_energy(d*86400, ncyc)/1e9, M) for d in ds])


def _quiet(fn):
    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()):
        return fn()


if __name__ == "__main__":
    puzzle(); litre(); flows(); inertia(); element(); boiloff(); three_clocks(); triga(); fig_data()
    print("wrote l_a_*.txt")
