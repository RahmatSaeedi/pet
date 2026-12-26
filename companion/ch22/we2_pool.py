"""WE 22-2 (A): pool heat-up rate and adiabatic time to +20 K."""
from scipy import optimize

import common as c
import model as m
import we_common as w
from homayoun.report import Report

pool = c.ch22("pool")
V, T0 = float(pool["volume_m3"]), float(pool["T0_C"])
rho, cp = c.water(T0, "rho"), c.water(T0, "cp")
Mcp = rho * V * cp
r = Report()
r.line("WE 22-2: heat-up of the teaching pool, no heat removal")
r.kv("M cp", Mcp / 1e6, ".1f", "MJ/K")
for lab, t in [("1 h", 3600.0), ("1 d", 86400.0)]:
    pw = float(m.way_wigner_ratio(t, w.T1)) * w.P0
    ps = float(w.ratio([t])[0]) * w.P0
    r.kv(f"{lab}: P by WW, dT/dt", f"{pw/1e3:.1f} kW, {pw/Mcp*3600:.3f} K/h")
    r.kv(f"{lab}: P by program, dT/dt", f"{ps/1e3:.1f} kW, {ps/Mcp*3600:.3f} K/h")
dT = 20.0
need = Mcp * dT
r.kv("energy for +20 K", need / 1e9, ".3f", "GJ")
for th in (100.0, 150.0, 200.0):
    r.kv(f"  WW energy at {th:.0f} h",
         float(m.way_wigner_energy(th * 3600, w.T1)) * w.P0 / 1e9, ".3f", "GJ")
tw = optimize.brentq(lambda s: float(m.way_wigner_energy(s, w.T1)) * w.P0 - need, 1.0, 1e8)
r.kv("time by the WW energy formula", tw / 3600, ".1f", "h")
tp = m.time_to_temperature(dT, rho * V, cp, lambda s: w.energy(s, n=300), 3e7)
r.kv("time by the program (groups + actinides)", tp / 3600, ".1f", "h")
r.save(c.out("we2_pool"))
