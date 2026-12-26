"""Lessons on loss of heat sink and loss of power: l_sink (pool without
cooling, at power and after shutdown; the adiabatic time to boil and the
looseness of that bound against Chapter 22's lossy pool; boil-off against
the inventory) and l_sbo (the loss-of-power timeline: flywheel coastdown,
shutdown, flow reversal, natural circulation, pool heat-up).
Pool: Chapter 22 (A-421); decay heat: Chapter 22 summation with
U-239/Np-239 after one Chapter 14 cycle."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

import common as c
import scen as s
from homayoun import data
from homayoun.report import Report, write_csv

m = c.own
H_FG = 2257.0e3      # J/kg, NIST water at 100 C (Ch 22 water22 table gives h_v - h_l)


def hfg():
    w = data.reg("water22.nist_saturation")
    T = np.array(w["T_C"], float)
    hl, hv = np.array(w["h_l"], float), np.array(w["h_v"], float)
    return float(np.interp(100.0, T, hv - hl)) * 1e3


def main():
    pool = data.reg("ch22.pool")
    V, T0, UA = (float(pool["volume_m3"]), float(pool["T0_C"]),
                 float(pool["UA_kW_K"]) * 1e3)
    rho, cp = c.c22.water(T0, "rho"), c.c22.water(T0, "cp")
    Mcp = rho * V * cp
    h_fg = hfg()
    tt = np.geomspace(1.0, 3.0e7, 120)
    Edec = np.array([s.decay_energy(x, n=200) for x in tt])
    E_of = lambda x: float(np.interp(np.log(x), np.log(tt), Edec)) if x > 1 else 0.0  # noqa: E731
    Pdec = lambda x: float(s.decay_ratio(max(x, 1.0))[0]) * c.P_NOM  # noqa: E731
    r = Report()
    r.line("Loss of heat sink: the teaching pool with no heat removal")
    r.kv("pool M cp", Mcp / 1e6, ".1f", "MJ/K")
    r.kv("heat of vaporisation at 100 C (Ch 22 table)", h_fg / 1e3, ".0f", "kJ/kg")
    r.kv("heating rate at 10 MW, all heat in the pool",
         c.P_NOM / Mcp * 3600, ".1f", "K/h")
    need = Mcp * (100.0 - T0)
    r.kv("energy to bring the pool to 100 C", need / 1e9, ".2f", "GJ")
    rows = []
    for ts_min in (0.0, 10.0, 30.0, 60.0, 120.0):
        ts = ts_min * 60.0
        Eop = c.P_NOM * ts
        if Eop >= need:
            rows.append([ts_min, math.nan, math.nan, math.nan])
            continue
        # decay energy needed = need - Eop
        left = need - Eop
        if left > Edec[-1]:
            tb = math.nan
        else:
            # root of E_decay(t) = left on the summation itself; the
            # 120-point table, interpolated in log t, is low by about
            # 0.5 d near 121 d (the energy curve is concave in log t)
            tb = float(brentq(lambda x: s.decay_energy(x, n=3000) - left,
                              1.0e5, float(tt[-1]), xtol=1.0, rtol=1e-10))
        rows.append([ts_min, (T0 + (Eop + E_of(86400.0)) / Mcp) - T0,
                     (Eop + E_of(7 * 86400.0)) / Mcp, tb / 86400.0])
    r.line()
    r.table(["shutdown after min", "rise at +1 d K", "rise at +1 wk K",
             "boil at day"], rows, [".0f", ".1f", ".1f", ".1f"])
    r.line("(shutdown at the given time after the sink is lost; rise = the")
    r.line(" adiabatic pool rise from the loss of sink, operating energy plus")
    r.line(" decay energy since shutdown; day = days after shutdown, nan if the")
    r.line(" operating energy alone already boils the pool)")
    h36 = c.handover(36)
    key = "grace.time_to_boiling_adiabatic"
    r.line()
    r.line("Time until the pool reaches 100 C, shutdown at once (Ch 36)")
    for lab, k in (("core after one cycle", key),
                   ("equilibrium core", key + ".equilibrium_core"),
                   ("equilibrium core and full rack",
                    key + ".equilibrium_core_and_rack")):
        r.kv(lab, h36[k]["value"], ".1f", "d")
    # lossy bracket
    r.line()
    t = np.concatenate((np.linspace(0, 3600, 361)[:-1],
                        np.linspace(3600, 200 * 86400.0, 6000)))
    P_of = lambda x: Pdec(x)  # noqa: E731
    T_ad, mb_ad = m.pool_state(t, P_of, Mcp, T0, h_fg=h_fg)
    T_lo, mb_lo = m.pool_state(t, P_of, Mcp, T0, UA=UA, T_amb=T0, h_fg=h_fg)
    rows = []
    for d in (1, 7, 30, 90, 120, 150, 200):
        j = int(np.argmin(abs(t - d * 86400.0)))
        rows.append([d, T_ad[j], mb_ad[j] / 1e3, T_lo[j], mb_lo[j] / 1e3])
    r.table(["day", "adiabatic C", "boiled t", "UA 0.8 kW/K C", "boiled t"],
            rows, [".0f", ".1f", ".1f", ".1f", ".1f"])
    first = np.where(T_ad >= 100.0 - 1e-6)[0]
    r.kv("adiabatic pool first reaches 100 C (shutdown at 0)",
         t[first[0]] / 86400 if len(first) else math.nan, ".1f", "d")
    r.kv("lossy pool maximum temperature", T_lo.max(), ".1f", "C")
    r.kv("lossy pool time of maximum", t[int(np.argmax(T_lo))] / 86400, ".1f", "d")
    r.line("(one-cycle core; the loss is 0.8 kW for each kelvin above 38 C)")
    ld = c.load(36, "l_e_dec")
    r.line("the same pool in Chapter 36's program (owner of this case):")
    for lab, kind, rack in (("core after one cycle", "one", False),
                            ("equilibrium core and full rack", "eq", True)):
        _, Tm, tm = ld.with_loss(kind, rack)
        r.kv("  " + lab, f"{Tm:.1f} C on day {tm / 86400:.1f}")
    jd = int(np.argmin(abs(t - 86400.0)))
    r.kv("steady rise for the decay power of day 1", P_of(86400.0) / UA, ".0f", "K")
    r.kv("time constant M cp / UA", Mcp / UA / 86400, ".1f", "d")
    inv = float(pool["surface_m2"]) * (float(pool["depth_m"]) - 1.5) * rho
    r.kv("water above the core top (A x 8.5 m)", inv / 1e3, ".0f", "t")
    j = int(np.argmin(abs(t - 90 * 86400.0)))
    r.kv("boil-off rate at 90 d (adiabatic bound)",
         Pdec(90 * 86400.0) / h_fg * 3600, ".1f", "kg/h")
    r.line("(boil-off gives the time scale of inventory loss from a hot pool;")
    r.line(" the lossy pool rests on one assumed coefficient, U-364)")
    r.save(c.out("l_sink"))
    write_csv("diagrams/data/ch37-sink.csv", ["day", "T_ad", "T_lossy"],
              [[t[j] / 86400, T_ad[j], T_lo[j]] for j in
               range(0, len(t), 60)])

    # -------------------------------------------------------- loss of power
    r = Report()
    r.line("Loss of electrical power: flywheel coastdown at 10 MW (A-422)")
    x = s.lof(flywheel=True, P=c.P_NOM, t_end=3600.0, n2=8000, max_step=2.0)
    r.kv("flywheel time constant (hyperbolic)", x["tau_h"], ".2f", "s")
    r.kv("flow trip (85 %) at", x["trip"], ".2f", "s")
    r.kv("flow reaches 15 % at", x["t15"], ".1f", "s")
    r.kv("first fuel maximum", f"{x['Tf1']:.2f} C at {x['t1']:.1f} s")
    r.kv("core flow passes zero at", x["rev"], ".1f", "s")
    r.kv("second fuel maximum", f"{x['Tf2']:.2f} C at {x['t2']:.0f} s")
    r.kv("core flow at 1 h (negative = upward)", x["W"][-1], ".3f", "kg/s")
    Pd1 = Pdec(3600.0)
    Wnc = abs(x["W"][-1])
    cp1 = c.c22.water(x["Tc"][-1], "cp")
    r.kv("decay power at 1 h", Pd1 / 1e3, ".1f", "kW")
    r.kv("coolant rise across the core at 1 h", Pd1 / (Wnc * cp1), ".1f", "K")
    r.kv("pool heat-up rate at 1 h", Pd1 / Mcp * 3600, ".3f", "K/h")
    r.line()
    r.line("Timeline (s after the loss of the pump supply)")
    rows = [["flow falls to 85 %: trip", x["trip"]],
            ["flow at 15 %", x["t15"]],
            ["core flow reverses", x["rev"]],
            ["second fuel maximum", x["t2"]],
            ["one hour", 3600.0]]
    r.table(["event", "time s"], rows, ["", ".1f"])
    r.line("(no electrical supply is assumed after the event; the passive")
    r.line(" response only; U-216: valve logic is not modelled)")
    r.save(c.out("l_sbo"))


if __name__ == "__main__":
    main()
