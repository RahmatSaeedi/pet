r"""Chapter 57 hand-over: RESULTS only, six fields per key.  Every key is this book's own arithmetic
(tag m); each note is generated from the variables that compute the value and names each input's tag.
Inputs live in the register group cell57 (A-1120 ... A-1139, tag c) and are not published here.
Nothing is a design value, a limit or an adequacy claim.  Raw strings only."""
import json
import math
import os

import common as c
import model as m
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch57", "expected", "handover.json")
SRC = "Chapter 57 teaching models (register group cell57, A-1120 ... A-1139, tag c; Chapter 32 batch activities and gammaK, tag m)"
RET = "2026-12-04"


def build():
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC, "retrieved": RET}

    d, P = c.D_OP, c.P_T
    muPb, muGl = c.mu_total("lead"), c.mu_total("lead_glass")
    wall = {}
    for n in ("F-18", "Cu-64", "Lu-177", "I-131"):
        kept, dropped = c.weights(n)
        T = m.required_T(P, c.BATCH_GBQ[n] * 1000.0, c.GK(n), d)
        x = m.thickness_for(T, kept, muPb)
        wall[n] = (x, kept, T)
        put(f"wall.Pb_mm.{n}_weekly_batch", 10 * x, "mm",
            f"line-resolved narrow beam, lines above {c.REF['E_cut_MeV']} MeV, mu = Chapter 33 total_with_coh; batch {c.BATCH_GBQ[n]:.4g} GBq (Chapter 32, m); target {P:g} uGy/h at {d:g} m (A-1120, c); dropped kerma share {dropped:.4f}; no buildup, a lower bound")
    n = "I-131"
    kept, _ = wall[n][1], 0
    Eavg = sum(E * w for E, w in kept) / sum(w for _, w in kept)
    x_mean = m.thickness_for(wall[n][2], [(Eavg, 1.0)], muPb)
    put("wall.mean_energy_shortfall_I-131", 100 * (1 - x_mean / wall[n][0]), "%",
        f"one line at the kerma-weighted mean energy {Eavg:.3f} MeV against the line-resolved wall; base: the line-resolved wall (Chapter 57)")
    x_gl = m.thickness_for(wall[n][2], kept, muGl)
    put("window.glass_mm.I-131_weekly_batch", 10 * x_gl, "mm", "same transmission as the lead wall, every kept line, glass mu from Chapter 33 (total_with_coh)")
    put("window.glass_over_lead_thickness.I-131", x_gl / wall[n][0], "1", "ratio of thicknesses, all kept lines")
    W, H = c.WIN["aperture_W_m"], c.WIN["aperture_H_m"]
    pane = W * H * (x_gl / 100) * c.RHO["lead_glass"] * 1e3
    put("window.stack_mass_kg.I-131_weekly_batch", pane, "kg", f"aperture {W:g} x {H:g} m (A-1125, c), glass density from Chapter 33; frame excluded")
    put("window.half_angle_plain_deg.I-131_weekly_batch", m.window_view_half_angle_deg(W, x_gl / 100, c.WIN["eye_distance_m"]), "deg", f"eye {c.WIN['eye_distance_m']:g} m behind the outer face (A-1125, c); straight-sided opening")
    K_h = m.kerma_rate(c.BATCH_GBQ[n] * 1000.0, c.GK(n), c.BRN["dose_distance_m"]) * 1e-6
    put("brown.dose_Gy_per_year.I-131_weekly_batch", K_h * c.BRN["hours_per_week"] * c.BRN["weeks_per_year"], "Gy", f"air kerma at {c.BRN['dose_distance_m']:g} m, {c.BRN['hours_per_week']:g} h/week, {c.BRN['weeks_per_year']:g} weeks (A-1126, c); the browning coefficient is invented and not published")
    put("penetration.clear_angle_deg", m.theta_clear_deg(c.PEN["bore_radius_mm"], c.PEN["wall_mm"]), "deg", f"atan(2a/w), a = {c.PEN['bore_radius_mm']:g} mm, w = {c.PEN['wall_mm']:g} mm (A-1124, c)")
    CA = c.CAIR
    Cc = m.leak_coeff(CA["leak_pct_per_h_at_test"], CA["V_m3"], CA["test_dp_Pa"], c.N_LEAK)
    kap = c.P_ATM * Cc / CA["V_m3"]
    put("leak.decay_time_half_test_s", m.decay_time_to(CA["test_dp_Pa"], CA["test_dp_Pa"] / 2, kap, c.N_LEAK), "s", f"closed form, n = {c.N_LEAK} (Chapter 51, c), {CA['leak_pct_per_h_at_test']:g} %/h at {CA['test_dp_Pa']:g} Pa (A-1129, c); falls from the test pressure to half of it")
    put("leak.inflow_L_h_at_operating_depression", m.leak_flow(Cc, abs(c.P_CELL_PA), c.N_LEAK) * 3.6e6, "L/h", f"same C and n, at {abs(c.P_CELL_PA):.2f} Pa (Chapter 51, A-1002)")
    S = c.SVC
    Qc = m.exhaust_m3_s(CA["V_m3"], c.ACH_CELL_H)
    Qh = m.heat_flow_needed(S["electric_W"], S["rho_air"], S["cp_air_J_kgK"], S["dT_allow_K"])
    put("exhaust.heat_over_containment_flow", Qh / Qc, "1", f"{S['electric_W']:g} W, rise {S['dT_allow_K']:g} K (A-1130, c) against {c.ACH_CELL_H:g} air changes per hour (Chapter 51) of this chapter's {CA['V_m3']:g} m3 cell (A-1129, c; Chapter 51's A-1009 volume is not used)")
    F = c.FLT
    lam = c.LAM("I-131")
    Sbq = F["airborne_per_batch"] * c.BATCH_GBQ["I-131"] * 1e9 / (7 * 86400.0)
    eta = 1 - 1 / c.DF_IODINE_BED
    Aacc = m.accumulated_activity(Sbq, eta, lam, F["years"] * 365.25 * 86400.0)
    put("filter.I-131_accumulated_MBq", Aacc * 1e-6, "MBq", f"airborne share {F['airborne_per_batch']:g} of each weekly batch (Chapter 51 A-1009, c; invented there too), bed DF {c.DF_IODINE_BED:.0f} (Chapter 51), {F['years']:g} years")
    put("filter.kerma_uGy_h_at_housing", Aacc * 1e-6 * c.GK("I-131") / F["housing_distance_m"] ** 2, "uGy/h", f"point source at {F['housing_distance_m']:g} m, gammaK (Chapter 32)")
    TP = c.TPT
    per = m.dpte_transfer_Bq(TP["surface_Bq_cm2"], TP["door_diameter_mm"], TP["smear_share"]) + TP["air_conc_Bq_m3"] * TP["gap_volume_mL"] * 1e-6
    hat = m.open_port_Bq(TP["air_conc_Bq_m3"], TP["open_port_area_cm2"], TP["v_exchange_m_s"], TP["open_time_s"])
    put("transfer.hatch_over_port_activity", hat / per, "1", "plain opening of a box WITHOUT suction against a double-door port, inputs A-1132 (c)")
    Ac = c.ACC
    for nn in ("F-18", "I-131"):
        K0 = m.kerma_rate(Ac["residual_GBq"] * 1000.0, c.GK(nn), Ac["distance_m"])
        put(f"access.wait_days.{nn}_residual", m.wait_time_h(K0, Ac["entry_target_uGy_h"], c.T12(nn)) / 24.0, "d", f"residual {Ac['residual_GBq']:g} GBq at {Ac['distance_m']:g} m, comparator {Ac['entry_target_uGy_h']:g} uGy/h (A-1135, c)")
    RL = c.REL
    A_cell = m.series_availability([m.avail(f, t) for f, t in zip(RL["mtbf_h"], RL["mttr_h"])])
    put("reliability.cell_availability", A_cell, "1", "series of four parts, MTBF and MTTR invented (A-1136, c), both in programme hours; no wait before entry in it (with the I-131 wait of this chapter 0.932)")
    CP = c.CAP
    occ = [o + t for o, t in zip(CP["occupancy_h"], CP["turnaround_h"])]
    load = sum(b * h for b, h in zip(CP["batches_per_week"], occ))
    put("capacity.cells_shared", math.ceil(load / (CP["week_hours"] * A_cell * CP["util_max"])), "1", f"load {load:.1f} cell-h/week over {CP['week_hours']:g} h x availability x ceiling {CP['util_max']:g} (A-1137, c), rounded up")
    ES = m.mean_service(CP["batches_per_week"], occ)
    lamb = sum(CP["batches_per_week"]) / CP["week_hours"]
    put("queue.mean_wait_h_two_cells", m.erlang_c(2, lamb * ES / A_cell) / (2 / ES - lamb / A_cell), "h", "Erlang C, Poisson arrivals, exponential service, availability-inflated load (Chapter 57 model)")
    import wall_scatter as ws
    for nn, v in ws.walls().items():
        put(f"wall.Pb_mm_with_scatter.{nn}", v["scatter"], "mm",
            f"same batch, target and distance as wall.Pb_mm.{nn}_weekly_batch, scattered photons counted: buildup per line from expected/wall_mc.json (Chapter 33 point_through, source 40 cm before the wall), mu without coherent scattering; F-18 is the DAILY batch at the end of irradiation")
    return out


if __name__ == "__main__":
    d_ = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d_, fh, indent=1, ensure_ascii=False)
    print(len(d_), "keys")
