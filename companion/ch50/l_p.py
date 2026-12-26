r"""The two pools of the puzzle (one cause at a time), settling of grains, and the figure
data of the chapter.  Outputs expected/l_p_*.txt and diagrams/data/ch50-*.csv.

The published test behind the puzzle: IAEA TRS-418 (2003), Table 5.8 and p. 108, and
IAEA-TECDOC-1637 (2009), section 5.3.2 (reactor RA6).  The numbers of the paper exercise
(A-993) are the book's own.  No limit, no recommendation."""
from __future__ import annotations

import math

import common as c
from common import m, Report
import l_c, l_d, l_e, l_f, l_g, l_h
from homayoun.report import write_csv

P = c.PUZ
MU, RHO = c.visc(c.T_POOL), float(c.c48.water(c.T_POOL, "rho"))
ETA_Q = l_e.ETA * l_e.Q_P / 3600.0            # m3/s cleaned by the loop


def v_s(d_um, rho_g=None):
    return m.stokes_m_s(d_um * 1e-6, P["rho_grain"] if rho_g is None else rho_g, RHO, MU)


def settle():
    r = Report()
    r.line("Lesson d6: grains in still water, and the race between floor and filter")
    r.kv("water at 38 C", f"rho {RHO:.1f} kg/m3, mu {MU * 1e3:.4f} mPa s")
    r.line("grain um   speed m/s     mm/h     5 m takes h   floor share")
    rows = {}
    for d in (1.0, 2.0, 5.0, 10.0, 20.0, 50.0):
        v = v_s(d)
        floor = v * c.A_SURF
        sh = floor / (floor + ETA_Q)
        rows[d] = dict(v=v, h=P["depth_still_m"] / v / 3600.0, share=sh)
        r.line(f"{d:6.0f}   {v:.3e}  {v * 3.6e6:9.1f}  {rows[d]['h']:9.2f}   {sh:6.3f}")
    d_eq = 10.0 * math.sqrt(ETA_Q / c.A_SURF / v_s(10.0))
    r.kv("grain for which floor and filter take equal shares", d_eq, ".2f", "um")
    r.kv("Reynolds number of the 50 um grain", RHO * v_s(50.0) * 50e-6 / MU, ".3f")
    load = P["dust_mg_L"] * P["depth_still_m"] * 0.1          # mg/L x m = g/m2 -> mg/cm2
    r.kv("deposit of 1 mg/L over 5 m", load, ".2f", "mg/cm2")
    mg = P["rho_grain"] * 1e3 * math.pi / 6.0 * (P["grain_um"] * 1e-6) ** 3 * 1e3      # mg
    r.kv("mass of one 10 um grain", mg * 1e6, ".3f", "ng")
    r.kv("grains per cm2", load / mg, ".3e")
    r.save(c.out("l_p_settle"))
    return dict(rows=rows, d_eq=d_eq, load=load)


def meter_shift(f=None):
    """uS/cm that the dust adds: only the dissolved share counts."""
    f = P["soluble_fraction"] if f is None else f
    ceq = P["dust_mg_L"] * f / P["M_eq_soluble"] * 1e3        # ueq/L
    return ceq * P["lam_soluble"] * 1e-3


def pit_um(kap=None, days=None, dV=None):
    return 1e4 * m.pit_radius_cm((P["days"] if days is None else days) * 86400.0,
                                 (P["kappa_uS_cm"] if kap is None else kap) * 1e-6,
                                 c.PIT["dV_V"] if dV is None else dV, c.M_AL, 3, c.RHO_AL, c.F)


def puzzle():
    r = Report()
    r.line("The puzzle: dust in still water, one meter reading")
    r.kv("grains reach the floor of the still pool in", P["depth_still_m"] / v_s(P["grain_um"]) / 3600.0, ".1f", "h")
    r.kv("time under water", P["days"], ".0f", "d")
    r.kv("the dust adds to the meter (2 % dissolves)", meter_shift(), ".4f", "uS/cm")
    r.kv("the same mass as table salt would add", P["dust_mg_L"] * 1e3 / 58.44 * (c.LAM["Na"] + c.LAM["Cl"]) * 1e-3, ".3f", "uS/cm")
    r.kv("characteristic pit depth, 2.5 uS/cm, 450 d", pit_um(), ".0f", "um")
    r.kv("  same in water of 1 uS/cm", pit_um(kap=1.0), ".0f", "um")
    r.kv("  conductivity that gives 100 um", P["kappa_uS_cm"] * (100.0 / pit_um()) ** 2, ".3f", "uS/cm")
    r.kv("uniform loss in 450 d at 0.1 uA/cm2", c.corrosion_budget()["pen_um_yr"] * P["days"] / 365.25, ".2f", "um")
    r.line()
    r.line("one input at a time: settling h | pit depth um | meter shift uS/cm")
    rng = {}
    for f in (0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5):
        a = P["depth_still_m"] / v_s(P["grain_um"] * f) / 3600.0
        b = pit_um(kap=P["kappa_uS_cm"] * f)
        s = meter_shift(P["soluble_fraction"] * f)
        rng[f] = (a, b, s)
        r.line(f"  x{f:4.2f}   {a:7.1f}   {b:6.0f}   {s:.4f}")
    sett = [P["depth_still_m"] * fz / m.stokes_m_s(P["grain_um"] * fd * 1e-6, RHO + (P["rho_grain"] - RHO) * fr, RHO, MU) / 3600.0
            for fz in (0.5, 1.5) for fd in (0.5, 1.5) for fr in (0.5, 1.5)]
    caps = [pit_um(P["kappa_uS_cm"] * a, P["days"] * b, c.PIT["dV_V"] * d) for a in (0.5, 1.5) for b in (0.5, 1.5) for d in (0.5, 1.5)]
    r.kv("all of depth, size, density at once +-50 %: settling", f"{min(sett):.1f} to {max(sett):.0f}", "", "h")
    r.kv("  longest settling over the time under water", max(sett) / 24.0 / P["days"], ".4f")
    r.kv("all of conductivity, time, voltage at once +-50 %: depth", f"{min(caps):.0f} to {max(caps):.0f}", "", "um")
    r.kv("stirred pool, 10 um grain: share to the floor", v_s(10.0) * c.A_SURF / (v_s(10.0) * c.A_SURF + ETA_Q), ".3f")
    for f in (0.5, 1.5):
        v = v_s(10.0 * f) * c.A_SURF
        r.kv(f"  grain x{f}", v / (v + ETA_Q), ".3f")
    r.save(c.out("l_p_puzzle"))
    return dict(cap=pit_um(), shift=meter_shift(), sett=(min(sett), max(sett)), caps=(min(caps), max(caps)))


def figdata():
    D = "diagrams/data/ch50-"
    rows = []
    for i in range(121):
        pH = 4.0 + 5.5 * i / 120.0
        rows.append([pH, sum(m.al_solubility(pH, l_d.GIB)) * c.M_AL * 1e6, sum(m.al_solubility(pH, l_d.AMO)) * c.M_AL * 1e6])
    write_csv(D + "solub.csv", ["pH", "gib", "amo"], rows)
    write_csv(D + "pit.csv", ["d", "k1", "k25", "k200"],
              [[t, pit_um(1.0, t), pit_um(2.5, t), pit_um(200.0, t)] for t in range(0, 451, 5)])
    k = l_e.ETA * l_e.Q_P / c.V_REG
    write_csv(D + "loop.csv", ["h", "clean", "feed"],
              [[t, math.exp(-k * t), 1 - math.exp(-k * t)] for t in range(0, 201, 2)])
    write_csv(D + "settle.csv", ["d", "h", "share"],
              [[d, P["depth_still_m"] / v_s(d) / 3600.0, 100.0 * v_s(d) * c.A_SURF / (v_s(d) * c.A_SURF + ETA_Q)]
               for d in [1.0 * 1.08 ** i for i in range(52)]])
    f = l_f.particles_per_day()["particles_g_d"]
    A, Lb, kk = c.FIL["area_m2"], c.FIL["bed_mm"] * 1e-3, c.FIL["k_clean_m2"]
    q = l_e.Q_P / 3600.0 / A
    d0 = m.darcy_dp_Pa(MU, q, Lb, kk)
    write_csv(D + "dp.csv", ["d", "kPa", "clean"],
              [[t, (d0 + m.cake_dp_Pa(MU, q, c.FIL["alpha_cake_m_kg"], f * t / A / 1e3)) / 1e3, d0 / 1e3] for t in range(0, 101, 5)])
    tr = l_g.tritium()
    lamT, kE, Nd = tr["lamT"], tr["res"]["register"]["kE"], tr["res"]["register"]["Nd"]
    Y = l_g.YEAR
    write_csv(D + "tritium.csv", ["a", "with", "without"],
              [[y, lamT * Nd * (1 - math.exp(-(lamT + kE) * y * Y)) / (lamT + kE) / 1e9, Nd * (1 - math.exp(-lamT * y * Y)) / 1e9]
               for y in [0.25 * i for i in range(81)]])


if __name__ == "__main__":
    settle()
    puzzle()
    figdata()
