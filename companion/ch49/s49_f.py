r"""Lessons f (dry cooler, wet against dry): the sink is the dry-bulb, and it is warmer."""
from __future__ import annotations

import common as c
import s49_d
import s49_e
import model as m
from homayoun.report import Report, write_csv

A = c.AIR
m48 = c.m48


def out(name):
    return f"companion/ch49/expected/{name}.txt"


def _cpm():
    w = c.w_for_wetbulb(c.TWB, c.TDB)
    return c.CPA + w * c.AIRP["cp_vapour_J_kgK"]


def _G_wet():
    return c.M_SEC / c.FILL["LG_design"]


def dry_rating(Tdb, k):
    """Counterflow idealisation: for air flow k x G_wet, the effectiveness and NTU needed to
    return the water to the Chapter 48 secondary inlet from the hot-water temperature.
    None for NTU when the duty cannot be met (effectiveness >= 1)."""
    Cw = c.M_SEC * c.CW_SEC
    Ca = k * _G_wet() * _cpm()
    Cmin, Cmax = min(Ca, Cw), max(Ca, Cw)
    Cr = Cmin / Cmax
    eps = c.Q_DUTY / (Cmin * (c.T_HOT_WATER - Tdb))
    ntu = m48.ntu_counter(eps, Cr) if eps < 1.0 else None
    return {"Ca": Ca, "Cw": Cw, "Cr": Cr, "eps": eps, "NTU": ntu,
            "UAcp": None if ntu is None else ntu * Cmin / _cpm(), "air_rise": c.Q_DUTY / Ca}


# [start: dry]
@c.memo
def dry(save=False):
    k0 = c.DRY["sizing_air_flow_ratio"]
    Tdb0 = c.T_SEC_IN - c.DRY["sizing_approach_K"]
    d0 = dry_rating(Tdb0, k0)
    # off-design: fixed NTU and air flow; the cold water follows from the duty:  Tc = Tdb + Q/(eps Cmin) - Q/Cw
    Cmin, Cr = min(d0["Ca"], d0["Cw"]), d0["Cr"]
    eps_fixed = m48.eff_counter(d0["NTU"], Cr)
    rows = []
    for Tdb in (10.0, 15.0, 20.0, 24.0, 28.0, 30.0, 32.0):
        Tc = Tdb + c.Q_DUTY / (eps_fixed * Cmin) - c.Q_DUTY / d0["Cw"]
        rows.append([Tdb, Tc, Tc - Tdb, s49_e.ua_ratio(Tc)])
    # counterflow is the best geometry; parallel flow with the same NTU is the worst: bracket for a crossflow coil
    eps_par = m48.eff_parallel(d0["NTU"], Cr)
    # NTU a parallel arrangement would need for the SAME effectiveness is infinite when eps > 1/(1+Cr)
    lim_par = 1.0 / (1.0 + Cr)
    # fan power at the sizing flow
    rho = s49_e.fan()["rho_da"]
    Pf = m.fan_power(k0 * _G_wet(), rho, c.DRY["dp_air_design_Pa"], k0 * _G_wet(), c.DRY["fan_efficiency"])
    res = {"d0": d0, "Tdb0": Tdb0, "rows": rows, "eps_par": eps_par, "lim_par": lim_par, "Pfan": Pf, "k0": k0}
    if save:
        r = Report()
        r.line("Chapter 49, lesson f: the dry cooler (counterflow idealisation)")
        r.kv("sizing dry-bulb = 30 C - approach", Tdb0, ".1f", "degC")
        r.kv("air flow = k x wet-tower air, k", k0, ".1f", "")
        r.kv("air mass flow", k0 * _G_wet(), ".1f", "kg/s")
        r.kv("moist-air c_p", _cpm(), ".1f", "J/(kg K)")
        r.kv("C_air", d0["Ca"] / 1e6, ".4f", "MW/K")
        r.kv("C_water", d0["Cw"] / 1e6, ".4f", "MW/K")
        r.kv("C_r = C_min/C_max", d0["Cr"], ".4f", "")
        r.kv("air temperature rise", d0["air_rise"], ".3f", "K")
        r.kv("effectiveness needed", d0["eps"], ".5f", "")
        r.kv("NTU needed (counterflow)", d0["NTU"], ".4f", "")
        r.kv("UA/c_p of the air side", d0["UAcp"], ".1f", "kg/s")
        r.kv("fan power at sizing flow", Pf / 1e3, ".2f", "kW")
        r.kv("parallel flow, same NTU: effectiveness", eps_par, ".4f", "")
        r.kv("parallel flow ceiling 1/(1+Cr)", d0 and 1 / (1 + Cr), ".4f", "")
        r.line()
        r.line("the SAME dry cooler on other days: cold water from the duty")
        r.table(["Tdb C", "cold water C", "approach K", "UA/UA48"], rows, [".1f", ".3f", ".3f", ".3f"])
        r.line("(inf = the Chapter 48 exchanger could not carry the duty at all)")
        r.save(out("l_f_dry"))
    return res
# [end: dry]


# [start: compare]
@c.memo
def compare(save=False):
    ks = c.DRY["air_flow_ratio"]
    w_ntu = s49_d.sizing()["c_fill"]
    rows, csv = [], []
    for Tdb in (12.0, 16.0, 20.0, 24.0, 28.0, 32.0):
        Twb = Tdb - (c.TDB - c.TWB)
        w = c.w_for_wetbulb(Twb, Tdb)
        h_in = A.h(Tdb, w)
        dem = m.merkel_demand(c.T_SEC_IN + c.RANGE, c.T_SEC_IN, h_in, 1.0, c.CW_SEC, A.h_sat, n=200)
        wet_cond = dem * c.M_SEC            # KaV in kg/s: transfer conductance the wet fill must supply
        row = [Tdb, Twb, wet_cond]
        for k in ks:
            d = dry_rating(Tdb, k)
            row.append(d["UAcp"] if d["UAcp"] is not None else float("inf"))
        rows.append(row)
        csv.append(row[:2] + [row[2]] + [min(v, 1e6) for v in row[3:]])
    # ratio of conductances at the sizing pair for the wet tower and the dry cooler at k = 3 (Tdb 20)
    res = {"rows": rows, "ks": ks, "wet_design_KaV": w_ntu * c.M_SEC}
    # the design pair itself
    d_design = [dry_rating(c.TDB, k) for k in ks]
    res["design_pair_possible"] = [d["eps"] < 1 for d in d_design]
    res["design_pair_eps"] = [d["eps"] for d in d_design]
    # fan power comparison at equal duty, wet at its design pair, dry at its sizing day
    rho = s49_e.fan()["rho_da"]
    Pwet = s49_e.fan()["P0"]
    Pdry = dry()["Pfan"]
    res.update(Pwet=Pwet, Pdry=Pdry)
    if save:
        r = Report()
        r.line("Chapter 49, lesson f2: transfer conductance, wet against dry, same duty")
        r.line("duty 10 MW, cold water 30 C, hot water 37.21 C, wet tower at L/G = 1")
        r.line("conductances in kg/s (KaV for wet, UA/c_p for dry); '-' = impossible")
        hdr = ["Tdb", "Twb", "wet KaV"] + [f"dry k={k:.0f}" for k in ks]
        cells = []
        for row in rows:
            cells.append([f"{row[0]:.0f}", f"{row[1]:.0f}", f"{row[2]:.1f}"] +
                         [("-" if v == float("inf") else f"{v:.0f}") for v in row[3:]])
        r.table(hdr, cells, ["", "", "", "", "", "", ""])
        r.line()
        r.line("at the design pair (Tdb 32, Twb 22): effectiveness the dry cooler would need")
        for k, e in zip(ks, res["design_pair_eps"]):
            r.kv(f"  k = {k:.0f}", e, ".4f", "(>= 1 means impossible)")
        r.line()
        r.kv("wet fan power (design, 22 C pair)", Pwet / 1e3, ".2f", "kW")
        r.kv("dry fan power (k = 3, sizing day)", Pdry / 1e3, ".2f", "kW")
        r.kv("ratio dry/wet", Pdry / Pwet, ".3f", "")
        r.save(out("l_f_compare"))
        write_csv("diagrams/data/ch49-compare.csv", ["Tdb", "Twb", "wet"] + [f"dry_k{int(k)}" for k in ks], csv)
    return res
# [end: compare]


if __name__ == "__main__":
    dry(True)
    compare(True)
    print("l_f: ok")
