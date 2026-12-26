"""WE 37-7 (A): loss of heat sink at power. Hand route: constant cp;
code route: the water enthalpy integral with the tabulated cp(T)."""
import numpy as np

import common as c
from homayoun import data
from homayoun.report import Report

pool = data.reg("ch22.pool")
V, T0 = float(pool["volume_m3"]), float(pool["T0_C"])
rho, cp = c.c22.water(T0, "rho"), c.c22.water(T0, "cp")
Mcp = rho * V * cp
r = Report()
r.line("WE 37-7: pool with no heat removal, 10 MW all deposited in the water")
r.kv("M cp at 38 C", Mcp / 1e6, ".1f", "MJ/K")
r.kv("hand: rate P / (M cp)", c.P_NOM / Mcp * 3600, ".2f", "K/h")
r.kv("hand: time 38 -> 100 C", (100 - T0) * Mcp / c.P_NOM / 3600, ".3f", "h")
Ts = np.linspace(T0, 100.0, 2001)
cps = np.array([c.c22.water(T, "cp") for T in Ts])
rhos = np.array([c.c22.water(T, "rho") for T in Ts])
E = float(np.trapezoid(rhos[0] * V * cps, Ts))     # constant mass: rho(38) V
r.kv("table: energy 38 -> 100 C, mass fixed", E / 1e9, ".3f", "GJ")
r.kv("hand: constant cp", (100 - T0) * Mcp / 1e9, ".3f", "GJ")
r.kv("table route time", E / c.P_NOM / 3600, ".3f", "h")
r.kv("difference table - hand", (E / (100 - T0) / Mcp - 1) * 100, ".2f", "%")
r.line("(the table is NIST cp(T) at 1.7 bar, Ch 13 overlay; the hand route")
r.line(" uses cp at 38 C; the difference is the variation of cp)")
r.kv("water above the core top lost at 10 MW boil-off (for scale)",
     float(pool["surface_m2"]) * (float(pool["depth_m"]) - 1.5) * rho
     / (c.P_NOM / 2.257e6) / 3600, ".1f", "h")
r.save(c.out("we7_sink"))
