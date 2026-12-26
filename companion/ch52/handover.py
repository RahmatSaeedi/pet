"""Chapter 52 hand-over (D-929 schema): {value, unit, note, tag, source, retrieved}.
Every key is a RESULT of this chapter's own arithmetic, tag "m" (D-936): the note
names each input and its tag and is GENERATED from the variables that compute the
value (D-929b).  The teaching inputs are (c) and live in the register group elec
(A-1020 ... A-1039), never in the hand-over.  Key names say WHICH object or basis
(D-932b).  Class 1 ... 4 are this book's own teaching classes, not IEEE 603 / 308
classes (U-510).  Writes expected/handover.json.
Provenance of the two chapter-37 numbers (2.6 s, 84 s): read from Chapter 37's PRINTED
output l_sbo.txt, NOT from a published key; they are used by l_timeline.py only and are
republished nowhere here (U-517).  Raw strings only.
2026-12-24: the two old reliability keys keep their names and values; their notes now say that
the condition is "both sources out AT 24 h".  Two new keys give the frequency of a blackout of
any duration and of one longer than the battery."""
import json
import math
import os

import common as c
import model as m
import night as nt

JSON = os.path.join(c.ROOT, "companion", "ch52", "expected", "handover.json")
SRC = "Chapter 52 model (companion/ch52)"
RETRIEVED = "2026-12-24"


def build() -> dict:
    out = {}

    def put(key, value, unit, note, tag="m", source=SRC):
        assert note and source and RETRIEVED and tag in ("a", "b", "c", "m")
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                    "source": source, "retrieved": RETRIEVED}

    loads = c.all_loads()
    d, u, b, g, t = c.DSL, c.UPS, c.BAT, c.GRID, c.TR
    src_loads = (f"{len(loads)} loads of the register list A-1022 (c) plus two loads computed from "
                 "Chapter 22 pump A-422 (c) and the book's HRR coolant flow (b, TECDOC-643 G-0)")
    P1, _, S1 = m.load_totals(loads, (1,))
    P123, _, S123 = m.load_totals(loads, (1, 2, 3))
    Pall, _, Sall = m.load_totals(loads)
    put("load.class_1.demand_kW", P1, "kW", f"sum of P x demand factor over class 1; {src_loads}")
    put("load.classes_1_to_3.demand_kW", P123, "kW", f"sum of P x demand factor over classes 1-3; {src_loads}")
    put("load.classes_1_to_3.demand_kVA", S123, "kVA",
        f"complex (vector) sum of P and Q over classes 1-3, not the sum of each load's kVA; {src_loads}")
    put("load.all_classes.demand_kVA", Sall, "kVA", f"complex sum over all four teaching classes; {src_loads}")

    need = max(P123 * d["margin"] / d["pf"], S123 * d["margin"])
    size = m.choose_size(need, d["sizes_kVA"])
    S_start = m.motor_start_kVA(c.MOT["largest_motor_kW"], c.MOT["eta_motor"], c.MOT["pf_motor"], c.MOT["lr_multiple"])
    dip = m.dip_at_gen(S_start, size, d["Xd2_pu"])
    gen_in = (f"margin {d['margin']:g}, pf {d['pf']:g}, X''d {d['Xd2_pu']:g} pu on the machine rating, "
              f"largest motor {c.MOT['largest_motor_kW']:g} kW with locked-rotor multiple {c.MOT['lr_multiple']:g} "
              "(all c, A-1023, A-1031)")
    put("diesel.classes_1_3.selected_size_kVA", size, "kVA",
        f"smallest size of the teaching menu not below the larger of the kW and kVA needs, {need:.1f} kVA; {gen_in}")
    put("diesel.classes_1_3.start_dip_pct", dip * 100, "%",
        f"S_start / (S_start + S_g / X''d) with S_start {S_start:.1f} kVA and no preload, size {size:g} kVA; {gen_in}; "
        f"compared in the lesson with a {d['dV_max'] * 100:g} % classroom threshold which is not any equipment's limit")
    put("diesel.classes_1_3.fuel_24h_L", P123 * c.TML["fuel_h"] * d["sfc_L_per_kWh"], "L",
        f"classes 1-3 demand {P123:.1f} kW x {c.TML['fuel_h']:g} h x {d['sfc_L_per_kWh']:g} L/kWh (c, A-1031, A-1037); "
        "constant specific consumption is an assumption")

    byid = {L["id"]: L for L in loads}
    ups_ids = ["it_comms", "cyc_control", "scanner"]
    S_avg = sum(byid[i]["P_kW"] * byid[i]["df"] / byid[i]["pf"] for i in ups_ids)
    S_pk = S_avg - byid["scanner"]["P_kW"] * byid["scanner"]["df"] / byid["scanner"]["pf"] + c.SCN["S_peak_kVA"]
    put("ups.ac_loads.peak_S_kVA", S_pk, "kVA",
        f"average S of {', '.join(ups_ids)} with the scanner's average replaced by its pulse S {c.SCN['S_peak_kVA']:g} kVA "
        f"(c, A-1022, A-1025); ASSUMPTION: the second scanner draws nothing in those three seconds; at its own average the peak is "
        f"{S_pk + byid['scanner']['P_kW'] * byid['scanner']['df'] / byid['scanner']['pf'] / 2:.1f} kVA and the chosen size does not change")
    put("ups.ac_loads.selected_size_kVA", m.choose_size(S_pk, u["sizes_kVA"]), "kVA",
        f"smallest size of the teaching menu (A-1032, c) not below the peak {S_pk:.2f} kVA")

    P_ac = sum(byid[i]["P_kW"] * byid[i]["df"] for i in ups_ids) * 1e3
    P_dc = P_ac / u["eta_inv"]
    V_end = b["n_cells"] * b["V_cell_end"]
    I_end = m.battery_const_power_current(P_dc, V_end)
    C_net = m.peukert_capacity_Ah(I_end, u["autonomy_h"], b["H_rate_h"], b["peukert_k"])
    C_des = m.battery_design(C_net, b["aging"], b["temp_factor"], b["margin"])
    put("battery.ups_ac_loads.design_capacity_Ah", C_des, "Ah",
        f"constant-power current {I_end:.1f} A at end voltage {V_end:g} V for {u['autonomy_h']:g} h, Peukert exponent "
        f"{b['peukert_k']:g} at the {b['H_rate_h']:g} h rate, x {b['aging']:g} ageing x {b['margin']:g} margin "
        "(all c, A-1032, A-1033); the exponent is a fit constant chosen for the lesson, not a cell datum")

    S_b = 1.0e6
    u_r, _ = m.tr_r_x(t["u_k"], t["P_k_kW"], t["S_kVA"])
    z = m.sc_impedance_pu(S_b, g["S_sc_mv_MVA"] * 1e6, g["X_over_R_mv"], t["S_kVA"] * 1e3, t["u_k"], u_r)
    Ik = m.sc_current_kA(z, S_b, g["V_lv_V"], g["c_voltage"])
    grid_in = (f"upstream {g['S_sc_mv_MVA']:g} MVA with X/R {g['X_over_R_mv']:g}, transformer {t['S_kVA']:g} kVA "
               f"with u_k {t['u_k'] * 100:g} % (c, A-1020, A-1021)")
    put("fault.lv_bus.initial_symmetrical_c1p05_kA", Ik, "kA",
        f"c V / (sqrt3 Z) on the {g['V_lv_V']:g} V bus with voltage factor c = {g['c_voltage']:g}; {grid_in}; "
        "one transformer in service")
    put("fault.lv_bus.peak_current_c1p05_kA", m.peak_factor(z.real / z.imag) * math.sqrt(2) * Ik, "kA",
        f"kappa sqrt2 I_k with kappa = 1 + exp(-pi R/X); same inputs as the initial symmetrical value; {grid_in}")

    import cmath
    z1 = m.sc_impedance_pu(S_b, g["S_sc_mv_MVA"] * 1e6, g["X_over_R_mv"], t["S_kVA"] * 1e3, t["u_k"], u_r)
    zs = (S_b / (g["S_sc_mv_MVA"] * 1e6)) * cmath.exp(1j * math.atan(g["X_over_R_mv"]))
    zcl = zs + (z1 - zs) / 2
    put("fault.campus.tie_open_c1p00_kA", m.sc_current_kA(z1, S_b, g["V_lv_V"], 1.0), "kA",
        f"vector impedance sum, c = 1; {grid_in}; one transformer feeds the bus")
    put("fault.campus.tie_closed_c1p00_kA", m.sc_current_kA(zcl, S_b, g["V_lv_V"], 1.0), "kA",
        f"vector sum with both {t['n_units']:g} transformers in parallel, c = 1; {grid_in}; the lesson names this a design "
        "tension and recommends neither choice")
    S_all = Sall
    put("transformer.campus.one_unit_loading_pct", m.tr_nminus1_loading(S_all, t["S_kVA"], t["n_units"]) * 100, "%",
        f"all-class demand {S_all:.1f} kVA (A-1022, tag c) on one {t['S_kVA']:g} kVA unit (A-1021, tag c) after losing the other; compared in the lesson with a "
        f"{c.CMP['n_minus_1_load_max'] * 100:g} % classroom ceiling which is not a rating")

    ps, rec, ie = c.PSA, c.REC, c.IE
    q, lam = ps["edg_fts"], ps["edg_ftr_per_h"]
    tau, T = rec["offsite_tau_h"], c.TESTING["mission_h"]
    Pb = m.blackout_prob_given_loop(q, lam, T, tau)
    ch38 = ("diesel start failure, run failure rate, grid recovery time constant and loss-of-supply frequency read by name "
            "from Chapter 38 (psa.components, psa.initiating_events, psa.recovery_and_hra; A-740, A-743, A-744, all c)")
    put("reliability.blackout_given_loss_of_supply.one_diesel", Pb, "-",
        f"CONDITION: both sources out AT {T:g} h, not a blackout of any duration. P(grid still down at {T:g} h and diesel unavailable), closed form of the lesson, start failure {q:g}, "
        f"run failure {lam:g} /h, recovery tau {tau:g} h; {ch38}")
    put("reliability.blackout_frequency.one_diesel", ie["loop_per_a"] * Pb, "1/a",
        f"loss-of-supply frequency {ie['loop_per_a']:g} /a x the probability above, so only blackouts that exist AT {T:g} h; "
        f"a blackout of any duration has its own key; {ch38}")
    ever = q + (1 - q) * lam / (lam + 1.0 / tau)
    put("reliability.blackout_any_duration_frequency.one_diesel", ie["loop_per_a"] * ever, "1/a",
        f"both sources out at some moment: loss of supply {ie['loop_per_a']:g} /a x [q + (1-q) lam/(lam+1/tau)]; no repair of the diesel; {ch38}")
    put("reliability.blackout_beyond_battery_frequency.one_diesel",
        ie["loop_per_a"] * ever * math.exp(-u["autonomy_h"] / tau), "1/a",
        f"as the any-duration key and then the grid stays away longer than {u['autonomy_h']:g} h, the discharge time chosen for the UPS battery; {ch38}")
    Pe, _, Se, _ = nt.totals()
    put("evening.ten_loads.demand_kW", Pe, "kW", "running case: sum of the ten loads of the evening list (A-1022, A-1740, c); a subset of the design-basis loads, no pool loads")
    put("evening.ten_loads.demand_kVA", Se, "kVA", "vector sum for the same ten loads (A-1022, A-1740, c)")
    return out


def load() -> dict:
    with open(JSON, encoding="utf-8") as fh:
        return json.load(fh)


if __name__ == "__main__":
    v = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(v, fh, ensure_ascii=False, indent=1)
    print(f"handover: {len(v)} keys")
