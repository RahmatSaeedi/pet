r"""Lessons e (climate sensitivity, fans): the wet-bulb is the sink."""
from __future__ import annotations

import common as c
import s49_d as l_d
import model as m
from homayoun.report import Report, write_csv

A = c.AIR


def out(name):
    return f"companion/ch49/expected/{name}.txt"


def _fill():
    return l_d.sizing()["c_fill"]


def ua_ratio(Tsec_in):
    """UA the Chapter 48 exchanger would need if the secondary entered at Tsec_in, relative to
    the design: same duty, same primary temperatures, secondary flow as in Chapter 48."""
    Thi = c.T_HOT_IN + c.ch48("balance.loop_temperature_rise")
    Tho = c.T_HOT_IN
    Tso = Tsec_in + c.RANGE
    d1, d2 = Thi - Tso, Tho - Tsec_in
    if d1 <= 0 or d2 <= 0:
        return float("inf")
    return (c.Q_DUTY / c.m48.lmtd_counter(Thi, Tho, Tsec_in, Tso)) / c.ch48("exchanger.UA_required")


# [start: climate]
@c.memo
def climate(save=False):
    cf, n = _fill(), c.FILL["n_fill"]
    rows, csv = [], []
    for Twb in (10.0, 14.0, 18.0, 20.0, 22.0, 24.0, 26.0, 28.0, 29.0, 29.5):
        Tdb = Twb + (c.TDB - c.TWB)
        w = c.w_for_wetbulb(Twb, Tdb)
        h_in = A.h(Tdb, w)
        Tc = m.cold_water(c.RANGE, h_in, 1.0, c.CW_SEC, A.h_sat, cf, Twb + 0.02, Twb + 60.0)
        dem = m.merkel_demand(c.T_SEC_IN + c.RANGE, c.T_SEC_IN, h_in, 1.0, c.CW_SEC, A.h_sat, n=200)
        rows.append([Twb, h_in / 1e3, Tc, Tc - Twb, dem, ua_ratio(Tc)])
        csv.append([Twb, Tc, Tc - Twb, dem])
    # does the dry-bulb matter at a fixed wet-bulb?  (it should hardly)
    db = []
    for Tdb in (24.0, 32.0, 40.0):
        w = c.w_for_wetbulb(c.TWB, Tdb)
        h_in = A.h(Tdb, w)
        Tc = m.cold_water(c.RANGE, h_in, 1.0, c.CW_SEC, A.h_sat, cf, c.TWB + 0.02, c.TWB + 60.0)
        db.append([Tdb, A.rh_from_w(Tdb, w) * 100, h_in / 1e3, Tc])
    # local sensitivity at the design wet-bulb: central difference
    def Tc_of(Twb):
        Tdb = Twb + (c.TDB - c.TWB)
        w = c.w_for_wetbulb(Twb, Tdb)
        return m.cold_water(c.RANGE, A.h(Tdb, w), 1.0, c.CW_SEC, A.h_sat, cf, Twb + 0.02, Twb + 60.0)
    slope = (Tc_of(c.TWB + 0.5) - Tc_of(c.TWB - 0.5)) / 1.0
    # a different pressure, same dry-bulb and same RELATIVE humidity
    res = {"rows": rows, "db": db, "slope": slope, "cf": cf}
    if save:
        r = Report()
        r.line("Chapter 49, lesson e: the fixed tower (sized at wet-bulb 22 C)")
        r.kv("fill coefficient c (sized at 22 C wet-bulb)", cf, ".6f", "")
        r.kv("range (fixed by duty and flow)", c.RANGE, ".4f", "K")
        r.kv("depression Tdb - Twb held at", c.TDB - c.TWB, ".1f", "K")
        r.line()
        r.table(["Twb C", "h_in kJ/kg", "cold C", "approach", "need@30C", "UA/UA48"], rows,
                [".1f", ".2f", ".3f", ".3f", ".4f", ".3f"])
        r.line("(need@30C = KaV/L the tower would need to hold the 30 C of Chapter 48;")
        r.line(" UA/UA48 = UA the Chapter 48 exchanger needs at that cold water)")
        r.line()
        r.line("the dry-bulb at a fixed wet-bulb of 22 C")
        r.table(["Tdb C", "RH %", "h_in kJ/kg", "cold C"], db, [".1f", ".2f", ".3f", ".4f"])
        r.line()
        r.kv("dTc/dTwb at the design wet-bulb", slope, ".4f", "K/K")
        r.save(out("l_e_climate"))
        write_csv("diagrams/data/ch49-climate.csv", ["Twb", "Tc", "approach", "demand"], csv)
    return res
# [end: climate]


# [start: fan]
@c.memo
def fan(save=False):
    cf, n = _fill(), c.FILL["n_fill"]
    w = c.w_for_wetbulb(c.TWB, c.TDB)
    h_in = A.h(c.TDB, w)
    pv = A.P * w / (A.eps + w)
    rho_in = (A.P - pv) / (c.R_UNIV / c.M_AIR * (c.TDB + 273.15)) + pv / (c.RV * (c.TDB + 273.15))
    rho_da = (A.P - pv) / (c.R_UNIV / c.M_AIR * (c.TDB + 273.15))      # kg of DRY air per m3 of this moist air
    G0 = c.M_SEC / c.FILL["LG_design"]
    rows = []
    for LG in (0.6, 0.8, 1.0, 1.2, 1.5, 2.0):
        G = c.M_SEC / LG
        Pf = m.fan_power(G, rho_da, c.FILL["dp_air_design_Pa"], G0, c.FILL["fan_efficiency"])
        Tc = m.cold_water(c.RANGE, h_in, LG, c.CW_SEC, A.h_sat, m.fill_supply(cf, LG, n), c.TWB + 0.02, c.TWB + 60.0)
        rows.append([LG, G, Pf / 1e3, Tc, Tc - c.TWB, Pf / c.Q_DUTY * 100])
    P0 = m.fan_power(G0, rho_da, c.FILL["dp_air_design_Pa"], G0, c.FILL["fan_efficiency"])
    # marginal price of cooling around the design point: fan power per kelvin of approach gained
    lo, hi = rows[1], rows[2]      # LG 0.8 and 1.0
    marg = (lo[2] - hi[2]) / (hi[3] - lo[3])
    # the question of the lesson: 29 degrees instead of 30
    lo_, hi_ = 0.5, 1.0
    for _ in range(60):
        mid = 0.5 * (lo_ + hi_)
        t = m.cold_water(c.RANGE, h_in, mid, c.CW_SEC, A.h_sat, m.fill_supply(cf, mid, n), c.TWB + 0.02, c.TWB + 60.0)
        lo_, hi_ = (mid, hi_) if t < c.T_SEC_IN - 1.0 else (lo_, mid)
    air29 = 2.0 / (lo_ + hi_)
    res = {"rho_da": rho_da, "V0": G0 / rho_da, "air29": air29, "dP29": P0 * (air29 ** 3 - 1), "rho_in": rho_in, "G0": G0, "P0": P0, "rows": rows, "marg_kW_per_K": marg}
    if save:
        r = Report()
        r.line("Chapter 49, lesson e2: air, fans and the price of a kelvin of approach")
        r.kv("inlet air density", rho_in, ".4f", "kg/m3")
        r.kv("design air mass flow (L/G = 1)", G0, ".2f", "kg/s")
        r.kv("dry air in one cubic metre", rho_da, ".4f", "kg/m3")
        r.kv("design air volume flow", G0 / rho_da, ".1f", "m3/s")
        r.kv("30 to 29 C: air, power, extra kW", f"{air29:.3f}, {air29**3:.3f}, {res['dP29']/1e3:.1f}")
        r.kv("pressure drop at design (assumed)", c.FILL["dp_air_design_Pa"], ".0f", "Pa")
        r.kv("fan power at design", P0 / 1e3, ".2f", "kW")
        r.kv("fan power / heat rejected", P0 / c.Q_DUTY * 100, ".3f", "%")
        r.line()
        r.table(["L/G", "G kg/s", "fan kW", "cold C", "approach", "fan % duty"], rows,
                [".2f", ".1f", ".2f", ".3f", ".3f", ".3f"])
        r.line()
        r.kv("fan kW bought per K gained, L/G 1 -> 0.8", marg, ".2f", "kW/K")
        r.save(out("l_e_fan"))
    return res
# [end: fan]


if __name__ == "__main__":
    climate(True)
    fan(True)
    print("l_e: ok")
