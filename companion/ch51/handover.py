"""Chapter 51 hand-over (read by name).

Every key carries value, unit, note, tag, source and retrieved (D-929). The tag is
AUTHORED per value (D-932a), never inferred: a value the book computes from (c) inputs
is `m`; the two class-law figures are `c`. Notes name the inputs and are generated from the same variables that compute the
value (D-929b). Inputs read from other chapters: Ar-41 production keys (Chapter 32,
tag m there) and the hot-cell week activity. Results of teaching models on INVENTED
inputs: not design values, not limits, not setpoints of any facility."""
from __future__ import annotations

import json
import math
import os

import common as c
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch51", "expected", "handover.json")
RETRIEVED = "2026-12-24"
SRC_M = "Chapter 51 teaching model (register vent51, tag c inputs A-1000 ... A-1019; invented teaching values)"
SRC_C = "Chapter 51 register vent51 (tag c): classroom figure; the law reproduces the tables of EU GMP Annex 1 (2022), which were read; ISO 14644-1 was not read (U-505)"
SRC_32 = "Chapter 51 model reading Chapter 32 keys by name (tag m there) with register vent51 (tag c) inputs"


def build() -> dict:
    V = c.V()
    R = c.R
    out = {}

    def put(key, value, unit, note, tag="m", source=SRC_M):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                    "source": source, "retrieved": RETRIEVED}

    H, MX, G, FN, IO, CHN, IT, IS = R("hall"), R("mixing"), R("gmp"), R("fan"), R("iodine"), R("chain"), R("intest"), R("isolation")
    AH, HC = R("ar41_hall"), R("hotcell")
    put("leak.Q_at_20Pa", V["leak_Q20"], "m3/h",
        f"power-law leak of the reference volume at 20 Pa, exponent {H['leak_exponent']} (A-1000)")
    put("network.p_lab_Pa", V["net_pl"], "Pa",
        "laboratory pressure of the three-room teaching network (A-1002, A-1003); gauge, relative to outside")
    put("network.p_cell_Pa", V["net_ph"], "Pa", "hot-cell pressure of the same network (A-1002, A-1003)")
    put("fan.q_clean_m3_s", V["drop_q"], "m3/s",
        f"operating flow: fan curve dp0 {FN['dp0_Pa']} Pa, q0 {FN['q0_m3_s']} m3/s, k {FN['k_sys_Pa_per_m3s2']}, clean-filter drop {FN['dp_filters_clean_Pa']} Pa (A-1017)")
    put("fan.q_loaded_m3_s", V["drop_q_loaded"], "m3/s", f"same with the filter drop multiplied by {FN['loaded_factor']} (A-1017)")
    put("mix.C_eq_Bq_m3", V["mix_Ceq"], "Bq/m3",
        f"S/Q for V {MX['room_volume_m3']} m3, n {MX['ach_per_h']}/h, source {MX['source_Bq_s']} Bq/s (A-1004)")
    put("ar41.hall_conc_Bq_m3", V["ar_C"], "Bq/m3",
        f"equilibrium Ar-41 in the hall, V {AH['V_hall_m3']} m3, n {AH['ach_per_h']}/h (A-1006); production read from Chapter 32 (tag m)",
        source=SRC_32)
    put("ar41.section_over_axis", V["ar_ratio"], "1",
        f"ratio of Chapter 32's section-integrated to axis-disc production; the closed form is {V['ar_Rclosed']:.7f}", source=SRC_32)
    put("cloud.kerma_uGy_h", V["cloud_Kpk"], "uGy/h",
        "air kerma rate in the infinite Ar-41 cloud of the hall concentration, point kernel (Chapter 32 gamma data, tag m)", source=SRC_32)
    put("n16.survival_30s", V["n16_surv"], "1", "exp(-lambda t) for 30 s of travel with the Chapter 32 N-16 half-life (tag m there)", source=SRC_32)
    put("hot.cell_changes_per_s", V["hot_nc"], "1/s", f"cell air change {HC['ach_per_h']}/h over 3600 s (A-1009)")
    put("filter.fibre_Pmax", V["fib_Pmax"], "1",
        f"maximum single-layer penetration over particle size, fibre {R('filter')['d_fibre_um']} um, solidity {R('filter')['solidity']} (A-1010); single-fibre formulas of Wang, KONA 30 (2013) 256-266")
    put("chain.DF_stage_with_bypass", V["df_DFeff"], "1",
        f"particles only, one stage: 1/(b+(1-b)/DF) for DF {CHN['DF_hepa_nominal']} and bypass {CHN['bypass_fraction']} (A-1012)")
    put("chain.pair_P_stage2_sometimes_ineffective", V["df_Pccf"], "1", f"penetration of two stages; probability w (not the beta of Chapter 38) that the second stage is useless while the first stays sound, w = {CHN['p_ccf_beta']} (A-1012)")
    put("iodine.DF_bed", V["io_DF"], "1",
        f"exp(k L/v) with k {IO['k_rate_per_s']}/s, L {IO['bed_depth_cm']} cm, v {IO['superficial_velocity_cm_s']} cm/s; molecular iodine on fresh dry charcoal, no bypass (A-1011)")
    put("ccf.system_Q_n2", V["ccf_Q2"], "1", f"beta model of two trains, Q {IS['p_close_fail']}, beta {IS['ccf_beta']} (A-1015)")
    put("door.stop_flow_m3_s", V["door_stop"], "m3/s",
        "net flow that just stops the buoyancy exchange in an open door of 2 m2, 2 m high, 3 K: (2/3) Cd A sqrt(2 g dT/T H); an estimate of the orifice model, not a required flow for any door")
    put("door.stop_speed_m_s", V["door_stop_v"], "m/s",
        "the same flow over the door area: a mean speed. sqrt(g' H) = 0.45 m/s is only the scale of the exchange and is not this speed")
    put("iodine.DF_bed_with_bypass", V["io_DF_bypass"], "1",
        "the bed of iodine.DF_bed with a bypass of 1e-3: 1/(b+(1-b)/DF); same conditions (molecular iodine, fresh dry charcoal, 5 cm, 25 cm/s). For an installed bed use this one, not the bypass-free value")
    put("ar41.vault_conc_Bq_m3", V["vault_C"], "Bq/m3",
        f"argon-41 in the cyclotron vault, V {R('ar41_vault')['V_vault_m3']} m3, n {R('ar41_vault')['ach_per_h']}/h (A-1007); the production of Chapter 32 carries a factor of about 4 down and 2 up",
        source=SRC_32)
    put("trip.cell_cross_time_s", V["time_cross"], "s",
        "time after BOTH exhaust fans lose power, supply running, at which the cell pressure reaches the outside pressure; fan speed 1/(1+t/4 s), fan curves; the pressure is not held by closed doors (gaps of A-1003)")
    put("trip.cell_cross_fraction", V["trip_f_cross"], "1",
        "share of BOTH extracts that REMAINS when the cell pressure, relative to outside, crosses zero; supply constant, still air (bisection on the three-room network, A-1003)")
    put("clean.C_eq_per_m3", V["clean_Ceq"], "1/m3",
        f"S/Q for V {G['room_V_m3']} m3, n {G['ach_per_h']}/h, source {G['source_per_s']:.1e}/s (A-1013)")
    put("clean.class_N_equivalent", V["clean_N"], "1",
        f"log10 of C_eq over (0.1/0.5)^{G['class_exponent']}; the exponent is checked only against the tables of EU GMP Annex 1 (U-505)")
    put("clean.recalled_class_exponent", G["class_exponent"], "1",
        "exponent of the class-limit law; it reproduces the tables of EU GMP Annex 1 (2022); ISO 14644-1 was not read",
        tag="c", source=SRC_C)
    put("clean.recalled_class5_at_0p5um", V["iso_lim5"], "1/m3",
        "10^5 (0.1/0.5)^2.08; EU GMP Annex 1 prints 3520",
        tag="c", source=SRC_C)
    put("intest.detection_limit_counts", V["it_LD"], "1", f"Currie L_D = 2.71 + 4.65 sqrt(B) with B {IT['background_per_s'] * IT['count_time_s']:.1f} counts (A-1016)")
    put("intest.min_penetration", V["it_Pmin"], "1", "L_D over the upstream count of one count time (A-1016)")
    put("we.fan_q_retrofit", V["we1_q"], "m3/s", "operating flow of the retrofit fan of worked example 51-1 (A-1019)")
    put("we.net_p_cell", V["we2_ph"], "Pa", "hot-cell pressure of worked example 51-2 (A-1019)")
    put("we.chain_DF", V["we3_DF_chain"], "1", "prefilter plus common-cause pair of worked example 51-3 (A-1019)")
    put("we.room_recovery_s", V["we4_trec"], "s", "time to fall from steady level to the class-7 comparator limit, worked example 51-4 (A-1019)")
    put("we.damper_Q_n2", V["we5_e2"], "1", "exact beta-model failure of two dampers, worked example 51-5 (A-1019)")
    put("we.test_min_P", V["we6_Pmin"], "1", "smallest measurable penetration of worked example 51-6 (A-1019)")
    return out


def main() -> None:
    out = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    print(f"wrote {len(out)} keys to expected/handover.json")


if __name__ == "__main__":
    main()
