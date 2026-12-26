"""Lessons f (buoyancy, flow reversal, low-flow regimes): l_buoyancy,
l_reversal, l_lowflow. Core path and nodes: common.Core (nominal resistance by
name from the Ch 20 hand-over, film h from Ch 21)."""
import math

import numpy as np
from scipy import optimize

import common as c
import model as m
from homayoun.report import Report

core = c.Core()
th = core.thermal()
cp = c.water(core.Tin, "cp")
Tin = core.Tin
Tc0 = Tin + c.P_NOM / (2 * th["Wcp"])
To0 = 2 * Tc0 - Tin
sc = c.load_csv("scram")                 # t, fission, decay; ends at 600 s
hist = c.load_csv("history")             # t, inf, cycle, day, ww_cycle
# Late fission tail: e-folding over the last 300 s of the scram table
_i3 = int(np.argmin(abs(sc[:, 0] - 300.0)))
T_LATE = float((sc[-1, 0] - sc[_i3, 0]) / math.log(sc[_i3, 1] / sc[-1, 1]))


def p_after(t):
    """Total power / P0 after the scram at t = 0.  Inside the scram table
    (t <= 600 s) read it; beyond, the decay heat comes from the same
    one-cycle summation column the table was built from (ch22-history.csv)
    and the fission tail decays with the table's late e-folding time.
    (Round 2: before this, np.interp held the 600-s value beyond the table.)"""
    if t <= sc[-1, 0]:
        return float(np.interp(t, sc[:, 0], sc[:, 1] + sc[:, 2]))
    dec = float(np.exp(np.interp(math.log(t), np.log(hist[1:, 0]),
                                 np.log(hist[1:, 2]))))
    return dec + float(sc[-1, 1]) * math.exp(-(t - sc[-1, 0]) / T_LATE)


# ---------------------------------------------------------- l_buoyancy
r = Report()
r.line("Buoyancy in the heated channels")
for T in (Tin, Tc0, To0, 60.0, 80.0):
    r.kv(f"water density at {T:.2f} C", c.water(T, "rho"), ".2f", "kg/m3")
b40 = c.beta_water(40.0)
r.kv("expansion coefficient beta at 40 C", b40, ".3e", "1/K")
r.kv("expansion coefficient beta at 60 C", c.beta_water(60.0), ".3e", "1/K")
r.kv("expansion coefficient beta at 80 C", c.beta_water(80.0), ".3e", "1/K")
r.save(c.out("l_buoyancy_a"))
r = Report()
B0 = core.buoyancy(Tc0, To0, False)
dp0 = core.dp_resist(core.W0, Tc0)
r.kv("heated length H", core.H, ".2f", "m")
r.kv("buoyancy at 10 MW, g (rho_in - rho_c) H", B0, ".2f", "Pa")
r.kv("  Boussinesq: g rho beta (Tc - Tin) H",
     m.G * c.water(Tin, "rho") * c.beta_water((Tin + Tc0) / 2) * (Tc0 - Tin) * core.H, ".2f", "Pa")
r.kv("core pressure loss at nominal flow", dp0 / 1e3, ".2f", "kPa")
r.kv("  Ch 20 hand-over dp_core", float(core.h20["dp_core_Pa"]) / 1e3, ".2f", "kPa")
r.kv("  ratio buoyancy / loss", B0 / dp0, ".2e")
r.kv("hydrostatic head of the channel water", m.G * c.water(Tc0, "rho") * core.H / 1e3, ".2f", "kPa")
rows = []
for dT in (5.0, 10.0, 20.0, 40.0):
    Tm = Tin + dT / 2
    rows.append([dT, m.G * (c.water(Tin, "rho") - c.water(Tm, "rho")) * core.H,
                 m.G * c.water(Tin, "rho") * c.beta_water((Tin + Tm) / 2) * dT / 2 * core.H])
r.table(["rise K", "table Pa", "Boussinesq Pa"], rows, [".0f", ".2f", ".2f"])
r.save(c.out("l_buoyancy_b"))

# ---------------------------------------------------------- l_reversal
r = Report()
r.line("Quasi-static flow reversal: when does the pump push equal buoyancy?")
r.line("pump-driven pressure dp0 c(t)^2 (affinity law), buoyancy at the")
r.line("forced-flow temperatures; scram at t = 0 (power from l_scram)")
r.kv("dp0 = core loss + buoyancy at 10 MW", (dp0 + B0) / 1e3, ".3f", "kPa")
tau_h = m.flywheel_tau(float(c.ch22("pump")["I_rotor_kgm2"]) +
                       float(c.ch22("pump")["I_flywheel_kgm2"]),
                       float(c.ch22("pump")["speed_rpm"]) * 2 * math.pi / 60,
                       c.water(Tin, "rho") * m.G * core.Q0 *
                       float(c.ch22("pump")["head_m"]) / float(c.ch22("pump")["efficiency"]))
rows = []
for lab, fl, t_hi in [("exp 1 s", lambda t: math.exp(-t / 1.0), 30.0),
                      ("exp 25 s", lambda t: math.exp(-t / 25.0), 600.0),
                      (f"hyp {tau_h:.1f} s", lambda t: 1.0 / (1.0 + t / tau_h), 5000.0)]:
    def g(t):
        cf = fl(t)
        W = core.W0 * cf
        Tc = Tin + p_after(t) * c.P_NOM / (2 * W * cp)
        To = 2 * Tc - Tin
        return (dp0 + B0) * cf ** 2 - core.buoyancy(min(Tc, 99.0), min(To, 99.0), False)
    ts = optimize.brentq(g, 0.1, t_hi, xtol=1e-6)
    cf = fl(ts)
    W = core.W0 * cf
    Tc = Tin + p_after(ts) * c.P_NOM / (2 * W * cp)
    rows.append([lab, ts, cf, p_after(ts), Tc - Tin, core.buoyancy(Tc, 2 * Tc - Tin, False)])
r.table(["coastdown", "t* s", "c*", "P/P0", "Tc-Tin K", "B Pa"], rows,
        ["", ".2f", ".4f", ".4f", ".2f", ".2f"])
r.kv(f"heat-up of stagnant channel water at P/P0 = {rows[1][3]:.4f} (exp 25 s)",
     rows[1][3] * c.P_NOM / th["Cc"], ".2f", "K/s")
r.kv("channel water heat capacity Cc", th["Cc"] / 1e3, ".1f", "kJ/K")
r.save(c.out("l_reversal"))

# ---------------------------------------------------------- l_reversal_b
# Like for like (round 2, physicist U-1): the quasi-static estimate above is
# at 10 MW, scram at t = 0, W = c W0.  The transient model starts at 12 MW,
# trips at 85 % flow and inserts the rods after the trip delay, and its
# bundle flow follows W/W0 ~ c^(2/1.75) (Blasius).  Change one at a time.
from homayoun import data as _d                                # noqa: E402
trip_flow = float(_d.reg("hrr_safety13.lof_trip_flow_fraction"))
t_delay = float(_d.reg("hrr_safety13.lof_trip_delay"))
n_law = 2.0 / 1.75
r = Report()
r.line("Quasi-static stagnation, like for like with the transient model:")
r.line("one change at a time (P0 scale, scram time, flow law)")
r.kv("trip flow fraction, delay after trip", f"{trip_flow:.2f}, {t_delay:.2f} s")
r.kv("bundle flow law exponent 2/1.75", n_law, ".3f")
rows = []
for lab, fl, t_hi, t_trip in [
        ("exp 25 s", lambda t: math.exp(-t / 25.0), 600.0, 25.0 * math.log(1 / trip_flow)),
        (f"hyp {tau_h:.1f} s", lambda t: 1.0 / (1.0 + t / tau_h), 5000.0,
         tau_h * (1 / trip_flow - 1))]:
    t_ins = t_trip + t_delay
    for case, scale, t0, nexp in [("10 MW, scram 0, W=c", 1.0, 0.0, 1.0),
                                  ("12 MW, scram 0, W=c", 1.2, 0.0, 1.0),
                                  ("12 MW, scram at ins., W=c", 1.2, t_ins, 1.0),
                                  ("12 MW, scram at ins., W=c^n", 1.2, t_ins, n_law)]:
        def g(t, fl=fl, scale=scale, t0=t0, nexp=nexp):
            cf = fl(t)
            W = core.W0 * cf ** nexp
            Tc = Tin + scale * p_after(max(t - t0, 1e-3)) * c.P_NOM / (2 * W * cp)
            return (dp0 + B0) * cf ** 2 - core.buoyancy(min(Tc, 99.0), min(2 * Tc - Tin, 99.0), False)
        ts = optimize.brentq(g, max(t0, 0.1) + 1.0, t_hi, xtol=1e-6)
        rows.append([lab if case.startswith("10") else "", case, ts, fl(ts),
                     scale * p_after(ts - t0)])
r.table(["coastdown", "case", "t* s", "c*", "P/P0(10 MW)"], rows,
        ["", "", ".2f", ".4f", ".4f"])
r.line("(rods start moving at trip + delay; P/P0 is on the 10 MW base)")
r.save(c.out("l_reversal_b"))

# ------------------------------------------------------------ l_lowflow
r = Report()
r.line("Low-flow regimes in a 2.23 mm x 66.5 mm channel")
r.kv("hydraulic diameter Dh (Ch 20 hand-over)", core.Dh * 1e3, ".4f", "mm")
r.kv("  own geometry minus Ch 20", core.dDh * 1e3, ".1e", "mm")
r.kv("551-channel velocity at 1000 m3/h", core.v551, ".4f", "m/s")
r.kv("  Ch 20 v_551_estimate", float(core.h20["v_551_estimate_m_s"]), ".4f", "m/s")
r.kv("  Ch 20 inner standard channel", float(core.h20["v_channel_m_s"]), ".3f", "m/s")
r.kv("  Ch 20 channel friction loss", float(core.h20["dp_friction_channel_Pa"]) / 1e3, ".2f", "kPa")
r.kv("  Ch 20 Darcy f (Blasius)", float(core.h20["f_darcy_channel"]), ".5f")
r.kv("friction length L from those three", core.L, ".4f", "m")
r.kv("friction loss of the 551-channel bundle", core.dp_fric0 / 1e3, ".2f", "kPa")
r.kv("  bundle velocity at the Ch 20 property temperature", core.v_ref, ".3f", "m/s")
r.kv("  ratio (v_bundle / v_inner)^1.75", (core.v_ref / float(core.h20["v_channel_m_s"])) ** 1.75, ".4f")
r.kv("lumped form losses K_form (rest of Ch 20 core loss)", core.K_form, ".3f")
r.kv("aspect ratio gap/width", core.aspect, ".4f")
fre = m.f_laminar_rect(1.0, core.aspect)
r.kv("laminar f Re (Darcy, Shah-London)", fre, ".2f")
k40 = c.water(40.0, "k")
r.kv("laminar Nu (parallel plates, 2 sides)", m.nu_laminar_plates(2), ".3f")
r.kv("  h = Nu k / (2 g) at 40 C", m.nu_laminar_plates(2) * k40 / (2 * core.gap), ".0f", "W/(m2 K)")
r.kv("  same Nu on D_h (Ch 21 form)", m.nu_laminar_plates(2) * core.Dh / (2 * core.gap), ".3f")
rows = []
for fr in (1.0, 0.3, 0.1, 0.05, 0.02, 0.01):
    W = core.W0 * fr
    Re = core.reynolds(W, 40.0)
    Pr = c.water(40.0, "mu") * c.water(40.0, "cp") / k40
    rows.append([fr, Re, m.f_laminar_rect(Re, core.aspect), m.f_blasius(Re),
                 m.dittus_boelter(Re, Pr) * k40 / core.Dh, core.h_film(W, 40.0)])
r.table(["W/W0", "Re", "f lam", "f Blasius", "h DB", "h used"], rows,
        [".2f", ".0f", ".4f", ".4f", ".0f", ".0f"])
r.line("(h used = larger of Dittus-Boelter and the laminar value)")
r.save(c.out("l_lowflow_a"))
r = Report()
nc = core.nc_steady(0.0111 * c.P_NOM * (1 - th["fd"]))
q2 = 0.0111 * c.P_NOM * (1 - th["fd"]) / core.area
h_l = m.nu_laminar_plates(2) * c.water(nc["Tc"], "k") / (2 * core.gap)
dTw = q2 / h_l
nu = c.water(nc["Tc"], "mu") / c.water(nc["Tc"], "rho")
Gr = m.G * c.beta_water(nc["Tc"]) * dTw * core.Dh ** 3 / nu ** 2
r.line("Natural circulation at P/P0 = 0.0111 (1 h after the cycle):")
r.kv("  mass flow, velocity", f"{nc['W']:.3f} kg/s, {nc['v']*1e3:.2f} mm/s")
r.kv("  Reynolds number", nc["Re"], ".1f")
r.kv("  mean heat flux", q2 / 1e3, ".2f", "kW/m2")
r.kv("  wall - water (laminar h)", dTw, ".2f", "K")
r.kv("  Grashof g beta dTw Dh^3/nu^2", Gr, ".1f")
r.kv("  Richardson Gr/Re^2", Gr / nc["Re"] ** 2, ".4f")
r.save(c.out("l_lowflow_b"))
