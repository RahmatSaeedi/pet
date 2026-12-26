"""Lessons on loss of coolant: l_drain (draining through a breach, level
against penetration elevation) and l_dry (heat-up of the uncovered core:
the adiabatic bound and its looseness against a lossy bracket).
Pool geometry from Chapter 22 (A-421); breach and dry-core values are
teaching assumptions (A-723, A-724). Nothing here is a design of a pool."""
from __future__ import annotations

import math

import numpy as np

import common as c
import scen as s
from homayoun import data
from homayoun.report import Report, write_csv

m = c.own


def pool():
    p = c.ch37  # noqa: F841
    pp = data.reg("ch22.pool")
    br = data.reg("ch37.breach")
    A = float(pp["surface_m2"])
    H = float(pp["depth_m"])
    a = math.pi / 4 * float(br["diameter_m"]) ** 2
    return A, H, a, float(br["Cd"]), br["elevations_m"], \
        float(br["core_bottom_m"]), float(br["core_top_m"])


def main():
    A, H, a, Cd, zs, z_bot, z_top = pool()
    r = Report()
    r.line("Draining a generic pool through a breach (Torricelli, no siphon)")
    r.kv("free surface A", A, ".1f", "m2")
    r.kv("depth H", H, ".1f", "m")
    r.kv("opening area a", a * 1e4, ".2f", "cm2")
    r.kv("discharge coefficient Cd", Cd, ".2f")
    r.kv("initial flow at the floor", m.drain_flow(a, H, Cd) * 1e3, ".1f", "L/s")
    r.kv("equivalent mass flow", m.drain_flow(a, H, Cd) * 998.0, ".1f", "kg/s")
    r.kv("decay-heat boil-off at 1 h (for scale)",
         s.decay_ratio(3600.0)[0] * c.P_NOM / 2.257e6, ".3f", "kg/s")
    rows = []
    for z in zs:
        h0 = H - z
        if z >= z_top:
            t_top = t_bot = math.nan
        elif z >= z_bot:
            t_top = m.drain_time(A, a, h0, z_top - z + 1e-12, Cd) if z_top > z \
                else math.nan
            t_bot = math.nan
        else:
            t_top = m.drain_time(A, a, h0, z_top - z, Cd)
            t_bot = m.drain_time(A, a, h0, max(z_bot - z, 1e-9), Cd) if z_bot > z \
                else math.nan
        # level asymptote: the level cannot fall below z
        rows.append([z, h0, t_top / 3600 if t_top == t_top else math.nan,
                     t_bot / 3600 if t_bot == t_bot else math.nan,
                     z, "top uncovered" if z < z_top else "covered"])
    r.line()
    r.table(["z m", "h0 m", "top bare h", "bottom bare h", "final level m",
             "core"], rows, [".1f", ".1f", ".2f", ".2f", ".1f", ""])
    r.line("(z = opening height above the pool floor; the level stops at z;")
    r.line(" core top 1.5 m, core bottom 0.9 m above the floor; nan = never)")
    # fraction of the way to the asymptote at long times
    r.line()
    r.line("Level against time for the opening at the floor (z = 0)")
    rows = []
    for t_h in (0.5, 1.0, 1.2, 2.0, 3.0):
        t = t_h * 3600
        # h(t) = (sqrt(H) - Cd a t sqrt(g/2)/A)^2
        root = math.sqrt(H) - Cd * a * t * math.sqrt(m.G / 2.0) / A
        h = max(root, 0.0) ** 2
        rows.append([t_h, h, "covered" if h > z_top else
                     ("partly" if h > z_bot else "bare")])
    r.table(["t h", "level m", "core"], rows, [".1f", ".2f", ""])
    r.save(c.out("l_drain"))
    def level(z, x_h):
        root = math.sqrt(H - z) - Cd * a * x_h * 3600 * math.sqrt(m.G / 2) / A
        return z + max(root, 0.0) ** 2

    write_csv("diagrams/data/ch37-drain.csv", ["t_h", "z0", "z1", "z3"],
              [[x, level(0.0, x), level(1.0, x), level(3.0, x)]
               for x in np.linspace(0, 3.5, 36)])

    # ------------------------------------------------------ dry core
    r = Report()
    r.line("Uncovered core: heat-up by decay heat, bound and lossy bracket")
    thp = c.c13.thermal_parts()
    Cf = thp["Cf"]
    area = thp["area"]
    dry = data.reg("ch37.dry_core")
    hair, eps, Tamb = float(dry["h_air_W_m2K"]), float(dry["emissivity"]), \
        float(dry["T_amb_C"])
    F_hot = (float(data.reg("hrr.hcf_radial_local")) *
             float(data.reg("hrr.hcf_engineering")) *
             float(data.reg("hrr.hcf_axial")))
    r.kv("fuel+clad heat capacity Cf", Cf / 1e6, ".3f", "MJ/K")
    r.kv("heated area", area, ".2f", "m2")
    r.kv("hot-spot power factor 1.4x1.2x1.5", F_hot, ".2f")
    t_unc = m.drain_time(A, a, H, z_top, Cd)
    r.kv("uncovery time (z = 0)", t_unc / 3600, ".3f", "h")
    # decay power as a function of time after shutdown
    tt = np.geomspace(60.0, 3.0e6, 60)
    rat = s.decay_ratio(tt)
    P_of_t = lambda x: float(np.interp(np.log(x), np.log(tt), rat)) * c.P_NOM  # noqa: E731
    t0 = t_unc
    grid = t0 + np.linspace(0, 6 * 3600.0, 21601)
    T_ad = m.heatup(grid, P_of_t, Cf, Tamb)
    T_lo = m.heatup(grid, P_of_t, Cf, Tamb, h_A=hair * area, eps_A=eps * area,
                    T_amb=Tamb)
    r.kv("decay power at uncovery", P_of_t(t0) / 1e3, ".1f", "kW")
    r.kv("core-average rate at uncovery",
         P_of_t(t0) / Cf * 60.0, ".3f", "K/min")
    rows = []
    for h in (0.25, 0.5, 1.0, 2.0, 4.0, 6.0):
        j = int(round(h * 3600 / (grid[1] - grid[0])))
        rise_ad = T_ad[j] - Tamb
        rise_lo = T_lo[j] - Tamb
        rows.append([h, T_ad[j], T_lo[j], rise_ad / rise_lo])
    r.line()
    r.table(["h after", "adiabatic C", "lossy C", "rise ratio"], rows,
            [".2f", ".1f", ".1f", ".2f"])
    r.line("(rise ratio = adiabatic rise / lossy rise: the looseness of the")
    r.line(" bound; above the clad solidus the numbers are meaningless)")
    sol_C = float(data.reg("materials24.clad_solidus_K")) - 273.15
    r.kv("clad solidus (Ch 24, secondary)", sol_C, ".1f", "C")
    # time to reach teaching levels
    r.line()
    rows = []
    for lev in (100.0, 200.0, 300.0, sol_C):
        i1 = np.where(T_ad >= lev)[0]
        i2 = np.where(T_lo >= lev)[0]
        hot = np.where(Tamb + F_hot * (T_ad - Tamb) >= lev)[0]
        rows.append([lev, (grid[i1[0]] - t0) / 60 if len(i1) else math.nan,
                     (grid[hot[0]] - t0) / 60 if len(hot) else math.nan,
                     (grid[i2[0]] - t0) / 60 if len(i2) else math.nan])
    r.table(["level C", "avg ad min", "hot-spot ad min", "avg lossy min"],
            rows, [".0f", ".1f", ".1f", ".1f"])
    r.line("(last row = Chapter 24 clad solidus; the others are teaching levels;")
    r.line(" none is a limit; hot-spot = ambient + 2.52 x core rise; nan = no)")
    r.line()
    r.line("What the bound leaves open")
    r.kv("water at the plate bottom (0.9 m) at",
         m.drain_time(A, a, H, z_bot, Cd) / 3600, ".3f", "h")
    r.kv("  minutes after the top",
         (m.drain_time(A, a, H, z_bot, Cd) - t0) / 60, ".1f", "min")
    ld = c.load(36, "l_e_dec")
    f = float(ld.core_ratio(t0, "eq")[0] / ld.core_ratio(t0, "one")[0])
    r.kv("equilibrium core / one-cycle core, decay power then", f, ".3f")
    T_eq = m.heatup(grid, lambda x: f * P_of_t(x), Cf, Tamb)
    r.kv("  its adiabatic rate", f * P_of_t(t0) / Cf, ".2f", "K/s")
    r.kv("  its time to the clad solidus",
         (float(np.interp(sol_C, T_eq, grid)) - t0) / 60, ".2f", "min")
    r.kv("  its adiabatic temperature after 5 min",
         float(np.interp(t0 + 300, grid, T_eq)), ".0f", "C")
    r.kv("one-cycle core: time to the clad solidus",
         (float(np.interp(sol_C, T_ad, grid)) - t0) / 60, ".2f", "min")
    Tl5 = float(np.interp(t0 + 300, grid, T_lo))
    air = hair * area * (Tl5 - Tamb)
    rad = eps * area * m.SIGMA_SB * ((Tl5 + 273.15) ** 4 - (Tamb + 273.15) ** 4)
    r.kv("lossy case after 5 min", Tl5, ".1f", "C")
    r.kv("  to the air by convection", air / 1e3, ".1f", "kW")
    r.kv("  by radiation", rad / 1e3, ".1f", "kW")
    r.kv("  decay power then", P_of_t(t0 + 300) / 1e3, ".1f", "kW")
    r.kv("lossy case, maximum", T_lo.max(), ".1f", "C")
    from scipy.optimize import brentq
    r.kv("  with the power held at its first value",
         brentq(lambda T: hair * area * (T - Tamb) + eps * area * m.SIGMA_SB
                * ((T + 273.15) ** 4 - (Tamb + 273.15) ** 4) - P_of_t(t0),
                50, 900), ".1f", "C")
    r.save(c.out("l_dry"))


if __name__ == "__main__":
    main()
