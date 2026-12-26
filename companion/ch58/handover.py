r"""Chapter 58 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic
(tag m); each note is generated from the variables that compute the value and names each input's
tag.  Inputs (register group rpharm58, A-1140 ... A-1159 and A-1620 ... A-1624, tag c) are not published here.
Nothing is a limit, a design value or an adequacy claim.  Raw strings only."""
import json
import math
import os

import common as c
import model as m
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch58", "expected", "handover.json")
SRC = "Chapter 58 teaching models (register group rpharm58, A-1140 ... A-1159, A-1620 ... A-1624, tag c; half-lives tag a)"
RET = c.RET


def build():
    out = {}

    def put(key, value, unit, note, src=SRC):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": src, "retrieved": RET}

    lam = c.LAM_F
    TL = c.TL
    mins = TL["stage_min"]
    T = sum(mins)
    put("clock.F-18.minute_cost", m.minute_cost(lam), "fraction",
        f"1 - exp(-lambda), lambda {lam:.6f} per min from the F-18 half-life (tag a, ENSDF via NuDat 3); exact, not first order")
    S = m.surv(T, lam)
    put("chain.survival", S, "fraction", f"exp(-lambda T), T = sum of the seven stage minutes = {T:.0f} min (A-1140, c)")
    put("chain.A_start_needed_MBq", m.eob_activity_needed(TL["A_door_MBq"], T, lam, TL["process_eff"]), "MBq",
        f"{TL['A_door_MBq']:.0f} MBq at the door (A-1140, c) divided by survival and by process efficiency {TL['process_eff']} (c)")
    rel = TL["stage_names"].index("release_tests")
    put("chain.release_stage_cost_stage_base", 1 - m.surv(mins[rel], lam), "fraction",
        f"decay loss in the release stage of {mins[rel]:.0f} min as a share of the activity at the START OF THAT STAGE (D-915); the chain-start base is smaller")
    EXP, INT = c.EXP, c.INT
    k0 = m.kerma_rate(c.GAMMA_F18, EXP["A_handled_MBq"], EXP["d_open_m"])
    per = k0 * EXP["t_manip_s"] / 3600.0
    put("dose.per_manipulation_unshielded_uGy", per, "uGy",
        f"Chapter 32 gammaK.F-18 (tag m there) x {EXP['A_handled_MBq']:.0f} MBq / d^2, d {EXP['d_open_m']} m, {EXP['t_manip_s']:.0f} s (A-1145, c); an UPPER bound, no shielding, point source")
    Tp = math.exp(-c.MU_PB * EXP["pot_Pb_mm"] / 10.0)
    put("dose.per_manipulation_pot_lower_bound_uGy", per * Tp, "uGy",
        f"as above times narrow-beam exp(-mu x), mu from Chapter 34 (tag m there), {EXP['pot_Pb_mm']} mm (c); a LOWER bound, buildup and the open top are not counted")
    put("risk.p_event_open_per_batch", m.p_any(INT["n_open"], INT["p_per_intervention"]), "fraction",
        f"1-(1-p)^n, n = {INT['n_open']} open interventions, p = {INT['p_per_intervention']} each (A-1144, c, independence assumed)")
    put("risk.p_event_closed_per_batch", m.p_any(INT["n_closed"], INT["p_per_intervention"]), "fraction",
        f"same p, n = {INT['n_closed']} (A-1144, c)")
    ISO = c.ISO
    pabs = ISO["p_atm_Pa"] + ISO["p_test_Pa"]
    ts = ISO["hold_min"] * 60.0
    dth = m.thermal_dp(pabs, ISO["dT_K"], ISO["T_K"])
    qth = m.leak_equivalent_of_dp(dth, pabs, ISO["V_m3"], ts)
    put("isolator.thermal_drift_Pa", dth, "Pa", f"p dT/T, dT {ISO['dT_K']} K, T {ISO['T_K']} K, p {pabs:.0f} Pa (A-1146, c)")
    put("isolator.smallest_hole_with_drift_um", m.hole_diameter(qth, ISO["p_test_Pa"], ISO["Cd"], ISO["rho_air_kg_m3"]) * 1e6, "um",
        f"orifice flow at {ISO['p_test_Pa']} Pa, Cd {ISO['Cd']}, volume {ISO['V_m3']} m3, hold {ISO['hold_min']} min (A-1146, c); drift treated as the noise floor")
    CLN = c.CLN
    put("clean.level_before_clean", m.level_before_clean(CLN["deposit_per_m2_h"], CLN["interval_h"], 2.0), "1/m2",
        f"g T/(1-10^-r), g {CLN['deposit_per_m2_h']} per m2 per h, T {CLN['interval_h']} h, r = 2 logs per clean (A-1147, c)")
    FLT = c.FLT
    put("filter.survivors_mean_per_batch", m.survivors_mean(FLT["bioburden_per_mL"], FLT["V_mL"], 5.0), "1",
        f"B V 10^-LRV with B {FLT['bioburden_per_mL']} per mL, V {FLT['V_mL']} mL, LRV 5 (A-1148, c)")
    STE = c.STE
    put("test.sterility_sample_detect_probability", m.p_detect_poisson(0.1, STE["sample_mL"]), "fraction",
        f"1-exp(-c v), c = 0.1 per mL, sample {STE['sample_mL']} mL (A-1149, c)")
    put("test.media_fill_bound_zero_failures", m.zero_failure_bound(3000, STE["alpha"]), "fraction",
        f"1 - alpha^(1/n), n = 3000 units, alpha {STE['alpha']} (A-1149, c); a bound on a rate, not a limit")
    put("em.volume_for_95_percent_per_unit_conc_m3", m.volume_for_detection(1.0, 0.95), "m3",
        "-ln(0.05)/c at c = 1 per m3; the sampled volume that finds one CFU per m3 with 95 % probability (Poisson); alpha = 0.05 (A-1149, c), c = 1 per m3 (A-1150, c)")
    VAL = json.load(open(os.path.join(ROOT, "companion", "ch58", "expected", "valid.json"), encoding="utf-8"))
    put("qc.critical_path_min", VAL["qc_cp"], "min", f"longest dependency chain of the 13 QC tasks (A-1141, c)")
    put("qc.makespan_one_operator_min", VAL["qc_makespan_1op"], "min", "greedy list scheduling, one operator, one of each instrument (A-1141, c); equals the exhaustive optimum of the operator order")
    put("qc.makespan_two_operators_min", VAL["qc_makespan_2op"], "min", "greedy list scheduling, two operators (A-1141, c)")
    QCC = c.QCC
    a_b = c.batch_activity(c.T_DISP)
    a_s = a_b * 1e6 * QCC["sample_mL"] / c.BL["vial_mL"]
    tw = m.wait_for_activity(a_s, QCC["a_max_Bq"], lam)
    put("qc.wait_for_counter_min", tw, "min", f"ln(A0/a_max)/lambda, sample {a_s:.2e} Bq ({QCC['sample_mL']} mL of the {a_b:.0f} MBq running batch at the end of dispensing, A-1621, c) to counter limit {QCC['a_max_Bq']:.1e} Bq (A-1154, c)")
    REL = c.REL
    put("release.breakeven_prior", m.breakeven_p(lam, REL["tau_min"], REL["s_detect"], REL["loss_ratio"]), "fraction",
        f"(1-exp(-lambda tau))/(s L), tau {REL['tau_min']} min, s {REL['s_detect']}, L {REL['loss_ratio']} (A-1156, c)")
    put("site.supply_flow_total_m3_s", VAL["rooms_Q_total"], "m3/s", "sum over the 14 rooms of area x height x ach/3600, ach per role (A-1142, c)")
    EXC = c.EXC
    put("excursion.cost_recovery_plus_hold", 1 - m.surv(c.REC_S / 60.0 + EXC["hold_min"], lam), "fraction",
        f"Chapter 51 we.room_recovery_s ({c.REC_S:.2f} s, tag m there) plus a hold of {EXC['hold_min']:.0f} min (A-1159, c), F-18")
    BL = c.BL
    put("line.survival_to_door", m.surv(c.T_DOOR, lam), "fraction",
        f"exp(-lambda T) of the running hospital batch, T = {c.T_DOOR:.0f} min from end of bombardment to dispatch (A-1621, c); decay only")
    put("line.activity_at_door_GBq", c.batch_activity(c.T_DOOR) / 1000.0, "GBq",
        f"{BL['A_eob_MBq'] / 1000:.1f} GBq at end of bombardment, practical synthesis yield {BL['practical_yield']} including the decay of {BL['stage_min'][1]:.0f} min (A-1621, c), then decay to {c.T_DOOR:.0f} min; samples not subtracted")
    f = STE["sample_mL"] / STE["batch_mL"]
    put("test.random_sample_share", f, "fraction",
        f"{STE['sample_mL']} mL of {STE['batch_mL']:.0f} mL (A-1149, c); also the chance that a perfect test of a random sample finds a single unit in the batch")
    pc = m.p_any(INT["n_closed"], INT["p_per_intervention"])
    po = m.p_any(INT["n_open"], INT["p_per_intervention"])
    put("risk.open_over_closed", po / pc, "1",
        f"risk.p_event_open_per_batch over risk.p_event_closed_per_batch, n {INT['n_open']} and {INT['n_closed']}, p {INT['p_per_intervention']} (A-1144, c), independent steps; a common cause pulls the ratio towards 1")
    put("test.silent_year_probability", (1 - po * f) ** INT["batches_per_year"], "fraction",
        f"chance that none of {INT['batches_per_year']} sterility tests (A-1144, c) finds anything although each batch holds one unit with chance {po:.4f}")
    return out


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    print(len(d), "keys")
