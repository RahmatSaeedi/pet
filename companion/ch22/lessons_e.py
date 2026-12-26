"""Lessons e (pump coastdown, loop momentum, power-to-flow ratio): l_pump,
l_loop, l_ratio. Teaching pump A-422; benchmark coastdowns hrr_safety13."""
import math

import numpy as np
from scipy import integrate

import common as c
import model as m
from homayoun import data
from homayoun.report import Report, write_csv

pp = c.ch22("pump")
core = c.Core()
rho = c.water(core.Tin, "rho")
w0 = float(pp["speed_rpm"]) * 2 * math.pi / 60.0
H = float(pp["head_m"])
eta = float(pp["efficiency"])
P_hyd = rho * m.G * core.Q0 * H
P_sh = P_hyd / eta
T0 = P_sh / w0
taus = data.reg("hrr_safety13.lof_tau_s")

# --------------------------------------------------------------- l_pump
r = Report()
r.line("Pump coastdown from the torque balance (teaching pump)")
r.kv("speed", float(pp["speed_rpm"]), ".0f", "rpm")
r.kv("  angular speed w0", w0, ".2f", "rad/s")
r.kv("flow Q0 (benchmark)", core.Q0, ".4f", "m3/s")
r.kv("hydraulic power rho g Q H", P_hyd / 1e3, ".2f", "kW")
r.kv("shaft power / efficiency", P_sh / 1e3, ".2f", "kW")
r.kv("torque at w0, T0 = P/w0", T0, ".1f", "N m")
rows = []
for lab, I in [("rotor only", float(pp["I_rotor_kgm2"])),
               ("rotor + flywheel", float(pp["I_rotor_kgm2"]) + float(pp["I_flywheel_kgm2"]))]:
    tau = m.flywheel_tau(I, w0, P_sh)
    rows.append([lab, I, tau, tau * (1 / 0.5 - 1), tau * (1 / 0.15 - 1)])
r.table(["case", "I kg m2", "tau s", "t(50%) s", "t(15%) s"], rows,
        ["", ".1f", ".3f", ".2f", ".2f"])
r.kv("rotational energy, rotor+flywheel",
     0.5 * (float(pp["I_rotor_kgm2"]) + float(pp["I_flywheel_kgm2"])) * w0 ** 2 / 1e3, ".1f", "kJ")
r.save(c.out("l_pump_a"))
r = Report()
r.line("Benchmark exponential coastdowns (problem definition)")
rows = []
for tau in taus:
    rows.append([tau, tau * math.log(2), tau * math.log(1 / 0.15), tau * math.log(1 / 0.02)])
r.table(["tau s", "t(50%) s", "t(15%) s", "t(2%) s"], rows, [".1f", ".2f", ".2f", ".2f"])
r.save(c.out("l_pump_b"))
r = Report()
tau_h = m.flywheel_tau(float(pp["I_rotor_kgm2"]) + float(pp["I_flywheel_kgm2"]), w0, P_sh)
r.line(f"Flow fraction: hyperbolic (tau {tau_h:.2f} s) vs exponential (25 s)")
rows = []
for t in [1.0, 5.0, 10.0, 30.0, 60.0, 120.0, 300.0, 600.0]:
    rows.append([t, float(m.coastdown_hyperbolic(t, tau_h)),
                 float(m.coastdown_exponential(t, 25.0)),
                 m.coasted_volume(tau_h, t, "hyp"), m.coasted_volume(25.0, t, "exp")])
r.table(["t s", "hyp", "exp", "vol hyp s", "vol exp s"], rows,
        [".0f", ".4f", ".4f", ".1f", ".1f"])
r.save(c.out("l_pump_c"))
tt = np.linspace(0, 120, 241)
write_csv(c.csv("coastdown"), ["t", "hyp_rotor", "hyp_fly", "exp1", "exp25"],
          [[x, float(m.coastdown_hyperbolic(x, m.flywheel_tau(float(pp["I_rotor_kgm2"]), w0, P_sh))),
            float(m.coastdown_hyperbolic(x, tau_h)), float(m.coastdown_exponential(x, 1.0)),
            float(m.coastdown_exponential(x, 25.0))] for x in tt])

# --------------------------------------------------------------- l_loop
LA = float(pp["loop_L_over_A_per_m"])
dp0 = rho * m.G * H
tau_f = LA * core.W0 / (2 * dp0)                  # (L/A) W0 / (2 dp0)
r = Report()
r.line("Loop momentum balance: fluid inertia against the pump")
r.kv("loop L/A (teaching)", LA, ".0f", "1/m")
r.kv("pump pressure rise rho g H", dp0 / 1e3, ".1f", "kPa")
r.kv("nominal mass flow W0", core.W0, ".2f", "kg/s")
r.kv("fluid time constant (L/A) W0/(2 dp0)", tau_f, ".3f", "s")
r.kv("  check: L/A x Q0 / (2 g H)", LA * core.Q0 / (2 * m.G * H), ".3f", "s")
r.save(c.out("l_loop_a"))
r = Report()


def coupled(I, t_end=60.0):
    """Rotor + fluid: I w' = -T0 (w/w0)(W/W0); (L/A) W'/rho... in kg/s:
    (L/A) dW/dt = dp0 [(w/w0)^2 - (W/W0)^2]."""
    def f(t, y):
        w, W = y
        return [-T0 * (w / w0) * (W / core.W0) / I,
                dp0 * ((w / w0) ** 2 - (W / core.W0) ** 2) / LA]
    te = np.linspace(0, t_end, 601)
    s = integrate.solve_ivp(f, (0, t_end), [w0, core.W0], t_eval=te, rtol=1e-10, atol=1e-10)
    return s.t, s.y[0] / w0, s.y[1] / core.W0


rows = []
for lab, I in [("rotor only", float(pp["I_rotor_kgm2"])),
               ("rotor + flywheel", float(pp["I_rotor_kgm2"]) + float(pp["I_flywheel_kgm2"]))]:
    tau = m.flywheel_tau(I, w0, P_sh)
    t, wr, Wr = coupled(I, 60.0)
    for x in (1.0, 5.0, 20.0):
        i = int(np.argmin(abs(t - x)))
        rows.append([lab if x == 1.0 else "", x, float(m.coastdown_hyperbolic(x, tau)), wr[i], Wr[i]])
r.table(["case", "t s", "hyp (no fluid)", "speed", "flow"], rows,
        ["", ".0f", ".4f", ".4f", ".4f"])
r.save(c.out("l_loop_b"))

# -------------------------------------------------------------- l_ratio
# decay + delayed-neutron fission power after a scram at t = 0 (l_scram CSV)
sc = c.load_csv("scram")
th = core.thermal()
dT0 = c.P_NOM / th["Wcp"]


def p_after(t):
    return float(np.interp(t, sc[:, 0], sc[:, 1] + sc[:, 2]))


r = Report()
r.line("Power-to-flow ratio after a scram at t = 0 with a coastdown")
r.kv("nominal core rise P0/(W0 cp)", dT0, ".2f", "K")
rows = []
cases = [("exp 1 s", lambda t: float(m.coastdown_exponential(t, 1.0))),
         ("exp 25 s", lambda t: float(m.coastdown_exponential(t, 25.0))),
         (f"hyp {tau_h:.1f} s", lambda t: float(m.coastdown_hyperbolic(t, tau_h)))]
for lab, fl in cases:
    for t in (1.0, 5.0, 20.0, 60.0, 300.0):
        x = p_after(t) / fl(t)
        big = fl(t) < 1e-3
        rows.append([lab if t == 1.0 else "", t, p_after(t),
                     f"{fl(t):.2e}" if big else f"{fl(t):.4f}",
                     "--" if big else f"{x:.3f}", "--" if big else f"{x * dT0:.1f}"])
r.table(["coastdown", "t s", "P/P0", "W/W0", "ratio", "rise K"], rows,
        ["", ".0f", ".4f", "", "", ""])
r.line("(rise = quasi-static outlet - inlet with the forced flow alone)")
r.save(c.out("l_ratio"))
tt = np.logspace(-1, np.log10(600.0), 120)
write_csv(c.csv("ratio"), ["t", "exp1", "exp25", "hyp"],
          [[x] + [min(p_after(x) / max(fl(x), 1e-300), 1e3) for _, fl in cases]
           for x in tt])
