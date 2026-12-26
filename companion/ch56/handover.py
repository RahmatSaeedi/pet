r"""Chapter 56 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic
(tag m); each note is generated from the variables that compute the value and names each input's
tag.  Inputs (register group aux56, A-1100 ... A-1119) are tag c and are not published here.
Nothing is a design value, a limit or an adequacy claim.  Raw strings only."""
import json
import math
import os

import common as c
import model as m
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch56", "expected", "handover.json")
SRC = "Chapter 56 teaching models (register group aux56, A-1100 ... A-1119, tag c; constants tag a)"
RET = "2026-12-24"
bar = 1.0e5


def build():
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC, "retrieved": RET}

    SUP, CONS = c.SUP, c.CONS
    items = m.demand_items(CONS, SUP["p_gauge_bar"], c.P0, c.SHOT_FREE_L)
    Qu = sum(q for _, q in items)
    Qc = m.capacity_from_use(Qu, SUP["leak_share"], SUP["growth"])
    put("air.use_free_L_min", Qu, "L/min", f"sum of five classroom consumers at {SUP['p_gauge_bar']} bar(g) (A-1102, A-1103, c); free air at {c.P0:.0f} Pa and {c.T0} K (A-1100, c)")
    put("air.capacity_free_L_min", Qc, "L/min", f"use x (1+{SUP['growth']}) / (1-{SUP['leak_share']}); leak as share of output, growth (A-1103, c)")
    dp = SUP["p_gauge_bar"] - SUP["p_low_gauge_bar"]
    put("air.receiver_for_starts_m3", m.receiver_for_starts(Qc, dp, SUP["max_starts_per_h"], c.P0), "m3", f"V = t_cycle Qc p_ref/(4 dp), {SUP['max_starts_per_h']} starts/h, window {dp} bar (A-1103, c)")
    put("air.ride_through_s", m.receiver_time_s(SUP["receiver_m3"] + SUP["pipe_m3"], SUP["p_gauge_bar"], SUP["p_min_actuator_gauge_bar"], Qu * SUP["essential_share"], c.P0), "s", f"leakage not counted; receiver plus pipe {SUP['receiver_m3'] + SUP['pipe_m3']:.2f} m3 down to {SUP['p_min_actuator_gauge_bar']} bar(g) at {SUP['essential_share']} of use (A-1103, c)")
    leak = SUP["leak_share"] * Qc
    put("air.ride_through_with_leak_s", m.receiver_time_s(SUP["receiver_m3"] + SUP["pipe_m3"], SUP["p_gauge_bar"], SUP["p_min_actuator_gauge_bar"], Qu * SUP["essential_share"] + leak, c.P0), "s", f"the same with an assumed leak of {leak:.0f} L/min that does not stop with the compressor ({SUP['leak_share']} of the capacity, A-1103, c); a measured leak decides between the two")
    MOI = c.MOI
    Mr = c.M_H2O / c.M_AIR
    pw = MOI["RH"] * c.psat(MOI["T_amb_C"])
    w_in = m.mixing_ratio(pw, c.P0, Mr)
    w_out = m.mixing_ratio(c.psat(MOI["T_after_C"]), c.P0 + SUP["p_gauge_bar"] * bar, Mr)
    rho_dry = (c.P0 - pw) * c.M_AIR * 1e-3 / (c.R * (MOI["T_amb_C"] + 273.15))
    put("air.condensate_g_per_m3_intake", (w_in - w_out) * rho_dry * 1000, "g/m3", f"intake {MOI['T_amb_C']} C, RH {MOI['RH']}, cooler outlet {MOI['T_after_C']} C (A-1104, c); psat from IF97 (tag b, Chapter 21)")
    PNE = c.PNE
    Ac, D, L = c.A_TUBE, c.D_TUBE, PNE["L_m"]
    dpn = c.DP_PA - PNE["friction_N"] / Ac
    rho = m.density_ideal(c.P0 + 0.5 * dpn, PNE["T_K"], c.M_AIR * 1e-3, c.R)
    u, f, re = m.steady_speed(dpn, L, D, rho, c.MU, PNE["k_loss"], c.M20.f_blasius)
    Me = PNE["capsule_mass_g"] * 1e-3 + rho * Ac * L
    k = Ac * rho * (f * L / D + PNE["k_loss"]) / 2
    put("pneumatic.steady_speed_m_s", u, "m/s", f"tube {L:.0f} m, bore {D*1000:.0f} mm (Chapter 26), dp {PNE['dp_bar']} bar (A-1106, c); Blasius from Chapter 20")
    put("pneumatic.transit_s", m.transit_time(Me, c.DP_PA * Ac - PNE["friction_N"], k, L), "s", "closed form with the air column mass included; same inputs; the model is not Chapter 26's assumed 4 s")
    CH29, CYL = c.CH29, c.CYL
    Vch = math.pi / 4 * (CH29["diameter_mm"] * 1e-3) ** 2 * CH29["length_cm"] * 1e-2
    n_ch = m.moles_ideal(CH29["fill_bar"] * bar, Vch, CH29["t_cold_K"], c.R)
    n_d = m.moles_ideal(CH29["fill_bar"] * bar, CYL["dead_L"] * 1e-3, c.T0, c.R)
    n_c = m.moles_ideal((CYL["fill_bar_abs"] - CYL["cutoff_bar_abs"]) * bar, CYL["water_L"] * 1e-3, c.T0, c.R)
    put("gas.fills_per_cylinder", n_c / (n_ch + n_d), "1", "usable moles (Z = 1, A-1107, c; about 6 % fewer with NIST densities) over chamber plus dead volume at the Chapter 29 fill condition (tag c there)")
    put("gas.purge_litres_flow_through", c.PUR["V_system_L"] * math.log(c.PUR["O2_start"] / c.PUR["O2_target"]), "L", "V ln(C0/C), perfectly mixed (A-1109, c)")
    y0 = c.COMP_AIR["O2"] / sum(c.COMP_AIR.values())
    Qv = c.ROOM["V_m3"] * c.ROOM["ach_per_h"] / 3600
    A_r = math.pi / 4 * (c.ROOM["leak_hole_mm"] * 1e-3) ** 2
    G = m.choked_flux(c.ROOM["leak_p_bar_abs"] * bar, c.T0, c.M_N2 * 1e-3, CYL["gamma_N2"], c.R)
    Qg = c.ORI["Cd"] * A_r * G / (c.M_N2 * 1e-3) * c.R * c.T0 / c.P0
    put("gas.hole_release_m3_s", Qg, "m3/s", f"choked N2, {c.ROOM['leak_hole_mm']} mm at {c.ROOM['leak_p_bar_abs']:.0f} bar, Cd {c.ORI['Cd']} (A-1108, A-1110, c); gamma 1.4, within 0.1 % of NIST")
    put("gas.room_o2_steady_unlimited", m.room_o2_steady(y0, Qv, Qg), "1", f"well-mixed room {c.ROOM['V_m3']:.0f} m3 at {c.ROOM['ach_per_h']} ach (A-1110, c); an unlimited source: the lowest value the fraction tends to")
    LAB = c.LAB
    put("lab.inert_cell_cylinders_per_year", LAB["inert_cell_L_min"] * 60 * 8766 / (LAB["cyl_water_L"] * LAB["usable_bar"] * bar / c.P0), "1", "continuous purge over 8766 h (A-1111, c)")
    put("crane.snatch_factor_2_m_min", m.snatch_factor(2.0 / 60, c.G, c.ROPE["stretch_mm"] * 1e-3), "1", f"1 + v/sqrt(g delta), delta {c.ROPE['stretch_mm']} mm (A-1114, c); Chapter 44 assumes 1.15 on its own")
    return out


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    print(len(d), "keys")
