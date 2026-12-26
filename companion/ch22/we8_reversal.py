"""Extra WE (N): flow reversal with the flywheel coastdown (hyperbolic,
A-422) at 10 MW, and the sensitivity of the reversal to the flapper loss
and to the buoyancy height above the core."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

pp = c.ch22("pump")
core = c.Core()
w0 = float(pp["speed_rpm"]) * 2 * math.pi / 60
P_sh = c.water(core.Tin, "rho") * m.G * core.Q0 * float(pp["head_m"]) / float(pp["efficiency"])
tau_h = m.flywheel_tau(float(pp["I_rotor_kgm2"]) + float(pp["I_flywheel_kgm2"]), w0, P_sh)
T_END = 3600.0


def run(K_scale=1.0, H_above=None, fl=None, P=c.P_NOM):
    M = c.lof_model(fl or (lambda t: 1.0 / (1.0 + t / tau_h)), P_init=P)
    if K_scale != 1.0 or H_above is not None:
        cr = c.Core()
        cr.K_fl *= K_scale
        if H_above is not None:
            cr.H_above = H_above
        M.dp_resist, M.buoyancy = cr.dp_resist, cr.buoyancy
    nm = M.kin.m
    te = np.concatenate((np.linspace(0, 100, 2001), np.linspace(100.5, T_END, 6800)))
    t, Y, t_trip, _ = m.lof_simulate(M, T_END, t_eval=te, max_step=2.0)
    Tf, Tc, W = Y[1 + nm], Y[2 + nm], Y[3 + nm]
    k = np.where(W < 0)[0]
    t_rev = float(t[k[0]]) if len(k) else math.nan
    Tc_rev = float(Tc[k[0]]) if len(k) else math.nan
    early = t < t_trip + 5.0          # before the insertion bites
    late = t > t_trip + 20.0          # after the power has fallen
    i1 = int(np.argmax(np.where(early, Tf, -1)))
    i2 = int(np.argmax(np.where(late, Tf, -1)))
    return dict(t=t, W=W, Tf=Tf, Tc=Tc, trip=t_trip, rev=t_rev,
                Tf2=float(Tf[i2]), t2=float(t[i2]), Tf1=float(Tf[i1]),
                t1=float(t[i1]), Tf0=float(Tf[0]), Tc_rev=Tc_rev,
                Tout=float(np.max(2 * Tc - M.Tin)), Wend=float(W[-1]))


r = Report()
r.line(f"Flywheel coastdown (hyperbolic, tau {tau_h:.2f} s) from 10 MW, scram")
b = run()
r.kv("trip (85 % flow)", b["trip"], ".2f", "s")
r.kv("steady fuel node at t = 0", b["Tf0"], ".2f", "C")
r.kv("first fuel maximum (near the trip)", f"{b['Tf1']:.2f} C at {b['t1']:.1f} s")
r.kv("core flow passes zero", b["rev"], ".1f", "s")
r.kv("second fuel maximum", f"{b['Tf2']:.2f} C at {b['t2']:.0f} s")
r.kv("  second minus first maximum", b["Tf2"] - b["Tf1"], ".2f", "K")
r.kv("outlet maximum", b["Tout"], ".2f", "C")
r.kv("core flow at 1 h", b["Wend"], ".3f", "kg/s")
rows = []
for x in (60.0, 300.0, 600.0, 800.0, 900.0, 1000.0, 1500.0, 3600.0):
    j = int(np.argmin(abs(b["t"] - x)))
    rows.append([x, 1 / (1 + x / tau_h), b["W"][j], b["Tf"][j], b["Tc"][j]])
r.table(["t s", "pump c", "W kg/s", "Tf C", "Tc C"], rows,
        [".0f", ".4f", ".3f", ".2f", ".2f"])
r.line()
r.line("Sensitivity of the reversal (flywheel case)")
rows = [["base", b["rev"], b["Tf2"], b["Wend"]]]
for lab, kw in [("flapper K x 4", dict(K_scale=4.0)),
                ("flapper K x 0.25", dict(K_scale=0.25)),
                ("hot column 1 m above", dict(H_above=1.0))]:
    x = run(**kw)
    rows.append([lab, x["rev"], x["Tf2"], x["Wend"]])
r.table(["case", "W = 0 s", "Tf max C", "W at 1 h"], rows,
        ["", ".1f", ".2f", ".3f"])
r.line()
r.line("Like-for-like at 12 MW (benchmark start): flywheel vs exp tau 25 s")
x12 = run(P=12.0e6)
e12 = run(P=12.0e6, fl=lambda t: math.exp(-t / 25.0))
rows = []
for lab, x in (("flywheel", x12), ("exp 25 s", e12)):
    rows.append([lab, x["Tf0"], x["Tf1"], x["rev"], x["Tc_rev"], x["Tf2"],
                 x["Tf2"] - x["Tf1"]])
r.table(["case", "Tf(0)", "1st max", "W = 0 s", "Tc at W=0", "2nd max",
         "2nd-1st"], rows, ["", ".2f", ".2f", ".1f", ".2f", ".2f", ".2f"])
r.line("(temperatures in C; 1st max near the trip, 2nd max after it)")
r.save(c.out("we8_reversal"))
