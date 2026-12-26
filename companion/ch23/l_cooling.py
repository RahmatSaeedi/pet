"""Lessons sec-ch23-g-convection and sec-ch23-g-chain: heat transfer from
the capsule to the water (Dittus-Boelter, annulus), the coolant rise along
the capsule, the full temperature chain and the levers.

    python companion/ch23/l_cooling.py
"""
import contextlib
import io
import math

from common import Report, data, model, save, t23, water_props
import capsule
from l_source import sources


def main() -> None:
    with contextlib.redirect_stdout(io.StringIO()):
        src = sources()
    base = capsule.chain("TeO2", src=src)
    cool = base["cool"]
    w = cool["props"]
    rep = Report()
    rep.line("Water in the annulus around the TeO2 capsule (NIST, 1.7 bar)")
    rep.kv("bulk temperature", base["t_b"], ".1f", "C")
    rep.kv("rho, cp", f"{w['rho']:.2f} {w['cp']:.1f}", "", "kg/m3, J/(kg K)")
    rep.kv("mu, k", f"{w['mu']:.4e} {w['k']:.4f}", "", "Pa s, W/(m K)")
    rep.kv("annulus r_o -> r_o + gap", f"{base['r_o']*1e3:.2f} -> {base['r_o']*1e3+3:.2f}", "", "mm")
    rep.kv("hydraulic diameter D_h", cool["D_h"] * 1e3, ".2f", "mm")
    rep.kv("velocity (teaching, A-444)", float(t23("flow")["v_m_s"]), ".2f", "m/s")
    rep.kv("Re", cool["Re"], ".0f")
    rep.kv("Pr", cool["Pr"], ".3f")
    rep.kv("Nu = 0.023 Re^0.8 Pr^0.4", cool["Nu"], ".2f")
    rep.kv("h = Nu k / D_h", cool["h"], ".0f", "W/(m2 K)")
    q_tot = base["q1"] + base["q1_w"]
    rep.kv("heat per metre to the water", q_tot, ".1f", "W/m")
    rep.kv("wall heat flux q''", q_tot / (2 * math.pi * base["r_o"]) / 1e3, ".2f", "kW/m2")
    rep.kv("film dT", base["t_wo"] - base["t_b"], ".2f", "K")
    l_cap = src["targets"]["TeO2"]["L"] / 100.0
    rise = model.coolant_rise(q_tot * l_cap, cool["mdot"], w["cp"])
    rep.kv("mass flow in the annulus", cool["mdot"], ".4f", "kg/s")
    rep.kv("coolant rise along the target", rise, ".3f", "K")
    t_sat = float(data.reg("water13.t_sat_C"))
    rep.kv("saturation temperature at 1.7 bar", t_sat, ".2f", "C")
    rep.kv("outer wall temperature", base["t_wo"], ".2f", "C")
    save(rep, "l_convection")
    rep = Report()
    rep.line("h and film dT against velocity (TeO2 capsule)")
    rows = []
    for v in (0.5, 1.0, 2.0, 4.0):
        c = capsule.chain("TeO2", v=v, src=src)
        rows.append([v, c["cool"]["Re"], c["h"], c["t_wo"] - c["t_b"], c["t_c"]])
    rep.table(["v m/s", "Re", "h W/m2K", "film dT K", "T_c C"], rows,
              [".1f", ".0f", ".0f", ".2f", ".1f"])
    save(rep, "l_velocity")
    rep = Report()
    rep.line("Temperature chain of the TeO2 capsule (He, 50 um, 2 m/s)")
    steps = [("coolant bulk", base["t_b"]), ("wall, water side", base["t_wo"]),
             ("wall, gap side", base["t_wi"]), ("target surface", base["t_s"]),
             ("target centre", base["t_c"])]
    prev = None
    rows = []
    for name, t in steps:
        rows.append([name, t, 0.0 if prev is None else t - prev])
        prev = t
    rep.table(["node", "T C", "rise K"], rows, ["", ".2f", ".2f"])
    tot = base["t_c"] - base["t_b"]
    rep.kv("total rise", tot, ".2f", "K")
    rep.kv("share of the target interior", (base["t_c"] - base["t_s"]) / tot, ".3f")
    rep.kv("share of the gap", (base["t_s"] - base["t_wi"]) / tot, ".3f")
    save(rep, "l_chain")
    rep = Report()
    rep.line("Levers: centre temperature of the TeO2 capsule")
    cases = [("base: He, 50 um, 2 m/s", {}),
             ("argon fill", {"gas": "Ar"}),
             ("nitrogen fill (air)", {"gas": "N2"}),
             ("He, 20 um gap", {"gap_mm": 0.02}),
             ("He, 200 um gap", {"gap_mm": 0.2}),
             ("velocity 1 m/s", {"v": 1.0}),
             ("velocity 4 m/s", {"v": 4.0})]
    rows = []
    for name, kw in cases:
        c = capsule.chain("TeO2", src=src, **kw)
        rows.append([name, c["t_s"], c["t_c"]])
    # half radius, same q per gram (mass / 4, same length)
    rows.append(["radius 3 mm (same W/g)", float("nan"), float("nan")])
    tg = src["targets"]["TeO2"]
    s2 = {"targets": dict(src["targets"]), "wall": src["wall"]}
    s2["targets"]["TeO2"] = dict(tg, r=0.3)
    c = capsule.chain("TeO2", src=s2)
    rows[-1] = ["radius 3 mm (same W/g)", c["t_s"], c["t_c"]]
    rep.table(["case", "T_s C", "T_c C"], rows, ["", ".1f", ".1f"])
    save(rep, "l_levers")


if __name__ == "__main__":
    main()
