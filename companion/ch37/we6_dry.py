"""WE 37-6 (N): the uncovered core, the adiabatic bound and its looseness.
Hand route: rate = P/C at uncovery and a constant-rate estimate of the time
to a level; code route: the decay-heat integral. Then the lossy bracket."""
import numpy as np

import common as c
import scen as s
from homayoun import data
from homayoun.report import Report

m = c.own
thp = c.c13.thermal_parts()
Cf, area = thp["Cf"], thp["area"]
dry = data.reg("ch37.dry_core")
Tamb = float(dry["T_amb_C"])
pp, br = data.reg("ch22.pool"), data.reg("ch37.breach")
import math
t_unc = m.drain_time(float(pp["surface_m2"]), math.pi / 4 *
                     float(br["diameter_m"]) ** 2, float(pp["depth_m"]),
                     float(br["core_top_m"]), float(br["Cd"]))
tt = np.geomspace(60.0, 3.0e6, 60)
rat = s.decay_ratio(tt)
P_of = lambda x: float(np.interp(np.log(x), np.log(tt), rat)) * c.P_NOM  # noqa: E731
r = Report()
r.line("WE 37-6: heat-up of the uncovered core after the drain")
P_u = P_of(t_unc)
r.kv("uncovery after shutdown", t_unc / 3600, ".3f", "h")
r.kv("decay power then", P_u / 1e3, ".1f", "kW")
r.kv("heat capacity of fuel + clad", Cf / 1e3, ".1f", "kJ/K")
rate = P_u / Cf
r.kv("hand: rate at uncovery", rate, ".3f", "K/s")
for lev in (200.0, 582.0):
    r.kv(f"hand: constant-rate time to {lev:.0f} C",
         (lev - Tamb) / rate / 60, ".2f", "min")
grid = t_unc + np.linspace(0, 1200.0, 4801)
Tad = m.heatup(grid, P_of, Cf, Tamb)
for lev in (200.0, 582.0):
    k = np.where(Tad >= lev)[0]
    r.kv(f"code: adiabatic time to {lev:.0f} C",
         (grid[k[0]] - t_unc) / 60, ".2f", "min")
r.kv("decay power fall during those minutes (5 min)",
     P_of(t_unc + 300) / P_u, ".4f")
T5 = float(np.interp(t_unc + 300, grid, Tad))
Tl = m.heatup(grid, P_of, Cf, Tamb, h_A=float(dry["h_air_W_m2K"]) * area,
              eps_A=float(dry["emissivity"]) * area, T_amb=Tamb)
T5l = float(np.interp(t_unc + 300, grid, Tl))
r.kv("5 min: adiabatic C", T5, ".1f")
r.kv("5 min: lossy bracket C", T5l, ".1f")
r.kv("5 min: rise ratio (looseness of the bound)", (T5 - Tamb) / (T5l - Tamb), ".2f")
r.save(c.out("we6_dry"))
