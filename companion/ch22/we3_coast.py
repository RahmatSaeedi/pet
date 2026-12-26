"""WE 22-3 (A): coastdown against decay power -- when does the forced-flow
fraction fall to the power fraction?"""
import math

import numpy as np
from scipy import optimize

import common as c
import model as m
from homayoun.report import Report

sc = c.load_csv("scram")
core = c.Core()
th = core.thermal()
dT0 = c.P_NOM / th["Wcp"]


hist = c.load_csv("history")


def p_after(t):
    """Fission (Ch 12 solver after the scram, l_scram) + decay power (one
    cycle, dh_core) as fractions of P0."""
    fis = float(np.interp(t, sc[:, 0], sc[:, 1], right=0.0))
    dec = float(np.exp(np.interp(np.log(t), np.log(hist[1:, 0]), np.log(hist[1:, 2]))))
    return fis + dec


pp = c.ch22("pump")
w0 = float(pp["speed_rpm"]) * 2 * math.pi / 60
P_sh = c.water(core.Tin, "rho") * m.G * core.Q0 * float(pp["head_m"]) / float(pp["efficiency"])
tau_h = m.flywheel_tau(float(pp["I_rotor_kgm2"]) + float(pp["I_flywheel_kgm2"]), w0, P_sh)
r = Report()
r.line("WE 22-3: forced-flow fraction against power fraction after a scram")
r.kv("nominal rise P0/(W0 cp)", dT0, ".2f", "K")
for lab, fl in [("exp 25 s", lambda t: math.exp(-t / 25.0)),
                (f"hyp {tau_h:.2f} s", lambda t: 1 / (1 + t / tau_h))]:
    tx = optimize.brentq(lambda t: fl(t) - p_after(t), 5.0, 5000.0)
    r.kv(f"{lab}: W/W0 = P/P0 at", tx, ".1f", "s")
    r.kv("  both fractions there", fl(tx), ".4f")
    x = 1.5 * tx
    r.kv(f"  at {x:.0f} s: ratio, rise",
         f"{p_after(x)/fl(x):.3f}, {p_after(x)/fl(x)*dT0:.1f} K")
for t in (80.0, 90.0, 100.0):
    ww = 0.0622 * (t ** -0.2 - (t + 40.14 * 86400) ** -0.2)
    r.kv(f"hand at {t:.0f} s: WW P/P0, exp(-t/25)", f"{ww:.4f}, {math.exp(-t/25):.4f}")
r.kv("program P/P0 at 90 s (decay + fission)", p_after(90.0), ".4f")
r.save(c.out("we3_coast"))
