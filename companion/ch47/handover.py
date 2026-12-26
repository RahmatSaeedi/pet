"""Chapter 47 hand-over (read by name).

Every key carries value, unit, note, tag, source and retrieved (D-929). The tag is
AUTHORED per value (D-932a): each is this book's own arithmetic on teaching inputs
(register group gt, A-920 ... A-931, tag c except the published field test and the
exact N_gamma, tag b; no site value was read from a document), so it is `m` (D-936). Notes are generated from
the same variables that compute the values (D-929b) and name the tag of each input.
They are teaching results of teaching models: not limits, not set points, not
adequacy claims, and no key locates any protective measure.
"""
from __future__ import annotations

import json
import os

import common as c
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch47", "expected", "handover.json")
RETRIEVED = "2026-12-24"
SRC = "Chapter 47 teaching models (register gt, tag c inputs)"


# [start: build]
def build() -> dict:
    V = json.load(open(os.path.join(ROOT, "companion", "ch47", "expected", "valid.json"), encoding="utf-8"))
    L, F, S = c.R("soil_layers"), c.R("footing"), c.R("settlement")
    G, T, RF = c.R("groundwater"), c.R("transport"), c.R("rainfall")
    P, W, FW, H = c.R("pipes"), c.R("pavement"), c.R("firewater"), c.R("holdup")
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note,
                    "tag": "m", "source": SRC, "retrieved": RETRIEVED}

    put("bearing.Nq_phi30", V["Nq30"], "1",
        "Prandtl factor e^(pi tan phi) tan^2(45 + phi/2) for phi = 30 deg; closed form, no input beyond the angle (tag c, A-920)")
    put("bearing.Ngamma_phi30_upper_bound", V["Ng30_n8"], "1",
        "kinematic upper bound of the weight-term factor for phi = 30 deg from a block mechanism with 8 rays and "
        "associated flow; it is an UPPER bound, not an exact value: the published exact plasticity value for a rough base WITHOUT surcharge (lambda = 0) is 14.75, "
        f"so this bound is {V['ng_ratio']:.2f} times the exact value (lesson e-ngamma; angle tag c, A-920)")
    put("bearing.qult_strip_design", V["qult_design"], "kPa",
        f"ultimate pressure of a {F['B_m']} m strip at {F['depth_m']} m depth in the fill with the water table "
        f"{L['z_water_m'] - F['depth_m']:.1f} m below the base, qNq + 0.5 gamma_eff B Ngamma; layer parameters (tag c, A-920), "
        f"Ngamma an upper bound for lambda = 0, {V['ng_ratio']:.2f} times the exact value there; the sum of three terms is neither a bound of qult nor the full solution")
    put("bearing.fs_strip_design", V["FS_actual"], "1",
        f"qult over the pressure {F['column_kN_per_m']} kN/m / {F['B_m']} m of the same strip (column load tag c, A-924); "
        f"sum of three terms with an upper-bound N_gamma: neither a bound nor the full solution, which is near {V['fs_lam']:.1f} (N_gamma with surcharge); "
        f"{V['fs_exact']:.2f} with N_gamma for no surcharge; a teaching ratio, not a verification against a code factor")
    put("bearing.fs_strip_Ngamma_no_surcharge", V["fs_exact"], "1",
        "the same strip and load with the published N_gamma = 14.75 for a rough base (tag b, A-910), exact only for lambda = q/(gamma B) = 0; "
        "with the surcharge of this strip it is a low estimate; teaching soil values (tag c, A-920)")
    put("bearing.fs_strip_Ngamma_with_surcharge", V["fs_lam"], "1",
        f"the same strip and load with N_gamma = {V['Ng_lam']:.1f} for its own surcharge ratio lambda = {V['lam_strip']:.3f}, from the fitted formula "
        "of Han et al. 2016 (eqs. 27 and 30, stated accuracy 2 %; tag b, A-910); teaching soil values (tag c, A-920)")
    put("settlement.clay_consolidation_raft_mm", 1000.0 * V["Sc_n12"], "mm",
        f"consolidation settlement of the {L['bottom_m'][2] - L['top_m'][2]:.0f} m clay layer under the raft, "
        f"{S['sub_n']} sublayers, e0, Cc and stresses from layer table (tag c, A-920 and A-925)")
    put("settlement.t90_yr", V["t90_yr"], "a",
        f"time for 90 % consolidation of the clay layer with cv = {S['cv_m2_per_yr']} m2/a (tag c, A-925) and drainage "
        f"through both faces (H_dr = half the layer)")
    put("groundwater.tank_flotation_factor_100a", V["FS_flood"], "1",
        "weight of the empty tank with its cover over the uplift if the GROUNDWATER stood at the 100-year flood level of the river, an upper case that needs a long flood; no wall friction; flood level read from "
        "Chapter 42 (tag m), grade assumed 7.5 m in the Chapter 42 datum (tag c, A-927), tank dimensions tag c, A-924. "
        f"The flood level carries a standard error of {V['flood_se']:.3f} m in Chapter 42's own note: the factor is "
        f"{V['fs_flood_1se']:.3f} one se higher and {V['fs_flood_truth']:.3f} at that chapter's stated generator truth "
        f"{V['flood_truth']:.3f} m, and it reaches 1 at {V['level_fs1']:.3f} m, so the margin is narrower than its input's error bar")
    put("groundwater.tank_balance_depth_m", V["z_balance"], "m",
        "depth of the water table below the ground at which the uplift equals the weight of the empty tank with 0.5 m of moist cover, "
        "without wall friction (dimensions tag c, A-924); a teaching result, not an alarm level")
    put("groundwater.boil_check_embed_2m", V["FS_boil_d2"], "1",
        "critical gradient (Gs - 1)/(1 + e) over the AVERAGE gradient across a 2 m embedment (tag c, A-920), lesson g-seep. The "
        "exit gradient next to the wall is above the average for a shallow wall and below it for a deep "
        "wall, so the direction of the error depends on the embedment: with the exit gradient from a 2-D flow net (assumed geometry) the "
        f"factor is {V['flow_Fexit_d2']:.3f} at d = 2 m and {V['flow_Fexit_d05']:.3f} at d = 0.5 m")
    put("groundwater.dewatering_Q_m3h", V["Q_dewater_m3h"], "m3/h",
        f"Dupuit unconfined well Q = pi k (H^2 - h^2)/ln(R/re) for the pit, k = {G['k_sand_m_s']} m/s, R = {G['R_m']} m "
        "(all tag c, A-923); depends on R only through ln R")
    put("transport.retardation_Co60", V["R_Co60"], "1",
        f"1 + rho_b Kd / n for Co-60 with Kd = {T['Kd_mL_g']['Co-60']} mL/g (tag c, A-926); dry density {T['rho_b_kg_m3']:.0f} kg/m3 = Gs/(1 + e) of the sand; linear equilibrium sorption assumed")
    put("transport.seepage_velocity_m_a", V["v_seep_m_yr"], "m/a",
        f"Darcy velocity k i over porosity: k = {T['k_aquifer_m_s']} m/s, gradient {T['gradient']}, n = {T['n']} (tag c, A-926)")
    put("drainage.peak_site_Q_m3s", V["Q_site"], "m3/s",
        f"rational method C i A/360 with the area-weighted C and the site area {V['A_site_ha']:.4f} ha read from Chapter 43 "
        "(space.site_area, tag m); the intensity curve is invented (tag c, A-927)")
    put("drainage.site_tc_min", V["tc_site"], "min",
        "overland time by the kinematic-wave equilibrium formula iterated with the intensity curve, plus pipe travel time (tag c, A-927 and A-928)")
    put("drainage.collector_diameter_mm", V["size_site_mm"], "mm",
        f"smallest of the teaching list of sizes (A-928) whose full-pipe Manning capacity at slope {P['slope']} exceeds the peak")
    put("segregation.apron_runoff_40min_m3", V["v_apron"], "m3",
        f"runoff of a {RF['apron_area_m2']:.0f} m2 hardstanding in a 40 min storm of the invented intensity curve (tag c, A-927)")
    put("holdup.F18_hold_h", V["hold_F18_h"], "h",
        f"decay time of F-18 for a concentration ratio {H['event_activity_MBq'] * 1e6 / H['event_volume_m3'] / H['reference_Bq_per_m3']:.0f} "
        "to a TEACHING reference concentration (tag c, A-929; it is not a discharge limit); half-life read from the nuclear data file (tag a)")
    put("pavement.wheel_load_kN", V["wheel_kN"], "kN",
        f"wheel load of a transporter of {W['transporter_mass_t']} t (tag c, A-930) carrying the plug mass read from "
        "Chapter 44 (route.plug_mass_t, tag m), heaviest axle share and two wheels per axle tag c")
    put("pavement.slab_bending_stress_kPa", V["sigma_slab"], "kPa",
        f"bending stress under a wheel for a {W['slab_h_m']} m slab on a Winkler foundation (k, E tag c, A-930); strip-beam model for a wheel far from the edges; a wheel near an edge or a corner can give more")
    put("firewater.retention_design_m3", V["fw_design"], "m3",
        f"{FW['flow_L_min']:.0f} L/min for {FW['duration_min']:.0f} min plus rain on {FW['catchment_m2']:.0f} m2 plus {FW['spill_m3']} m3 spill, "
        f"with freeboard fraction {FW['freeboard_fraction']} (all tag c, A-931); a teaching volume, not a design basis")
    put("firewater.isolation_both_fail_beta", V["P_both_ccf"], "1",
        f"probability that two isolation devices both fail to close with beta-factor {FW['beta_ccf']} (tag c, A-931); "
        "common cause dominates the independent product")
    return out
# [end: build]


def main():
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    lines = [f"{k:42s} {v['value']:.6e} {v['unit']}" for k, v in d.items()]
    with open(JSON.replace(".json", ".txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
