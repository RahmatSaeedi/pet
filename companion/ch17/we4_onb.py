"""WE 17-4 (N): tornado sensitivity of a teaching ONB margin at the hot
spot of the HRR core (links to Ch 21, where the hot-channel model
is built properly).

Benchmark inputs (hrr group, TECDOC-643): power, coolant flow, inlet
temperature and pressure, channel gap and width, number of plates, meat
size, hot-channel factors; water properties at 1.7 bar (NIST, water13);
ONB superheat from the SI Bergles-Rohsenow form (PLTEMP/ANL guide).
Output: expected/we4_onb.txt; plot data diagrams/data/ch17-tornado.csv."""
from __future__ import annotations

import numpy as np

import common as c
import model
from homayoun.report import Report, write_csv

R = c.R


def props(T: float, name: str) -> float:
    tab = R("water13.nist_isobar")
    return float(np.interp(T, tab["T_C"], tab[name]))


def onb_inputs() -> dict:
    o = R("ch17.onb")
    w, l, h = (float(v) for v in R("hrr.meat").split(" x "))
    n_plates = R("hrr_safety13.plates_total")
    return {"P_W": R("hrr.power") * 1e6, "flow_m3h": R("hrr.coolant_flow"),
            "T_in": R("hrr.inlet_temperature"), "p_bar": R("hrr.inlet_pressure"),
            "gap_m": R("hrr.water_channel") * 1e-3,
            "width_m": R("hrr_safety13.channel_inner_width_mm") * 1e-3,
            "n_chan": n_plates, "heated_area_m2": n_plates * 2 * (l * 1e-3) * (h * 1e-3),
            "f_q": R("hrr.hcf_radial_local") * R("hrr.hcf_axial") * R("hrr.hcf_engineering"),
            "f_dT": o["f_dT"], "z_frac": o["z_frac"], "fd": o["fd"],
            "h_mult": 1.0, "onb_mult": 1.0, "T_sat": R("water13.t_sat_C")}


def perturbations() -> list[tuple[str, str, float, bool]]:
    """(label, input key, one-sd step, relative?) from A-325."""
    u = R("ch17.onb")["unc"]
    return [("power", "P_W", u["P_rel"], True),
            ("coolant flow", "flow_m3h", u["flow_rel"], True),
            ("inlet temperature", "T_in", u["T_in_K"], False),
            ("pressure", "p_bar", u["p_bar"], False),
            ("channel gap", "gap_m", u["gap_mm"] * 1e-3, False),
            ("hot-spot factor", "f_q", u["f_q_rel"], True),
            ("h correlation", "h_mult", u["h_rel"], True),
            ("ONB correlation", "onb_mult", u["onb_rel"], True)]


def shifted(x: dict, key: str, step: float, rel: bool, sign: int) -> dict:
    y = dict(x)
    y[key] = x[key] * (1 + sign * step) if rel else x[key] + sign * step
    if key == "p_bar":               # saturation temperature moves with pressure
        y["T_sat"] = x["T_sat"] + sign * step * tsat_slope()
    return y


def tsat_slope() -> float:
    """dT_sat/dp near 1.7 bar (K/bar) from two NIST saturation points."""
    t = R("ch17.tsat_points")
    return (t["T_C"][1] - t["T_C"][0]) / ((t["p_MPa"][1] - t["p_MPa"][0]) * 10.0)


# [start: solve]
def solve():
    x = onb_inputs()
    base = model.onb_margin(x, props)
    rows = []
    for lab, key, step, rel in perturbations():
        lo = model.onb_margin(shifted(x, key, step, rel, -1), props)["margin"]
        hi = model.onb_margin(shifted(x, key, step, rel, +1), props)["margin"]
        rows.append((lab, lo - base["margin"], hi - base["margin"]))
    rows.sort(key=lambda t: -max(abs(t[1]), abs(t[2])))
    return x, base, rows
# [end: solve]


def main():
    x, b, rows = solve()
    r = Report()
    r.line("teaching ONB margin at the hot spot, nominal inputs:")
    r.kv("average heat flux (W/m2)", b["q_avg"], ".4e")
    r.kv("hot-spot factor F_q", x["f_q"], ".3f")
    r.kv("hot-spot heat flux (W/m2)", b["q_hot"], ".4e")
    r.kv("core coolant rise (K)", b["dT_core"], ".3f")
    r.kv("bulk temperature at the hot spot (C)", b["T_b"], ".3f")
    r.kv("velocity (m/s), D_h (mm)", f"{b['v']:.3f}  {1e3 * b['dh']:.3f}")
    r.kv("Re, Pr", f"{b['re']:.0f}  {b['pr']:.3f}")
    r.kv("h Dittus-Boelter (W/m2 K)", b["h"], ".0f")
    r.kv("wall temperature T_w (C)", b["T_w"], ".3f")
    r.kv("ONB superheat (K)", b["dT_onb"], ".3f")
    r.kv("T_ONB = T_sat + superheat (C)", b["T_onb"], ".3f")
    r.kv("margin T_ONB - T_w (K)", b["margin"], ".3f")
    r.line()
    r.line("tornado: change of the margin (K) for -1 sd and +1 sd of each input")
    r.table(["input", "-1 sd", "+1 sd"], [list(t) for t in rows], ["s", "+.3f", "+.3f"])
    half = [(abs(t[2] - t[1]) / 2) for t in rows]
    r.kv("quadrature sum of the larger changes (K)",
         float(np.sqrt(sum(max(abs(t[1]), abs(t[2])) ** 2 for t in rows))), ".3f")
    r.kv("sum of the larger changes (K)",
         float(sum(max(abs(t[1]), abs(t[2])) for t in rows)), ".2f")
    r.kv("quadrature sum of half-ranges (K)", float(np.sqrt(np.sum(np.square(half)))), ".3f")
    r.kv("dT_sat/dp used (K/bar)", tsat_slope(), ".2f")
    r.save("companion/ch17/expected/we4_onb.txt")
    write_csv("diagrams/data/ch17-tornado.csv", ["i", "lo", "hi"],
              [[len(rows) - i, t[1], t[2]] for i, t in enumerate(rows)])


if __name__ == "__main__":
    main()
