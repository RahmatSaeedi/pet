"""Chapter 53 hand-over (read by name).

Every key carries value, unit, note, tag, source and retrieved (D-929). The tag
is AUTHORED per value (D-932a): each value is this book's own arithmetic on
teaching inputs (register group ictl, A-1040 ... A-1048, all tag c; the documents
opened support terms and methods, not these numbers), so it is `m`. Notes name the inputs and are generated from the same
variables that compute the value (D-929b). Two inputs are read by name from
other chapters: the dangerous common-cause beta (Chapter 5, tag c there) and
the Wilks key of Chapter 37 for the audit comparison. These are results of
teaching models on INVENTED inputs: not design values, not limits, not
setpoints of any facility."""
from __future__ import annotations

import json
import math
import os

import common as c
import model as m
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch53", "expected", "handover.json")
RETRIEVED = "2026-12-04"
SRC = "Chapter 53 teaching models (register ictl, tag c inputs, A-1040 ... A-1047)"
SOURCES = {
    "vote.channel_unavailability": "Chapter 53 mean channel unavailability from invented failure rates and a test interval (A-1040, A-1041, tag c)",
    "vote.miss_1oo2_beta": "Chapter 53 beta-factor form on the channel q (A-1040, A-1041 tag c; beta read from Chapter 5, tag c there)",
    "vote.miss_2oo3_beta": "Chapter 53 beta-factor form on the channel q (A-1040, A-1041 tag c; beta read from Chapter 5, tag c there)",
    "spurious.rate_1oo2_per_a": "Chapter 53 exact rate of spurious commands of an invented channel (A-1040, A-1041, tag c)",
    "spurious.rate_2oo3_per_a": "Chapter 53 exact rate of spurious commands of an invented channel (A-1040, A-1041, tag c)",
    "setpoint.srss_2sigma_au": "Chapter 53 square root of the sum of squares of seven invented terms (A-1043, tag c); arbitrary units, no facility",
    "setpoint.linear_over_srss": "Chapter 53 ratio of two sums of the same invented terms (A-1043, tag c); no facility",
    "setpoint.window_au": "Chapter 53 margin on an invented variable in arbitrary units (A-1043, A-1044, tag c); NOT a setpoint of any facility",
    "software.failure_free_demands": "Chapter 53 zero-failure demand count for an invented target and confidence (A-1045, tag c)",
    "software.joint_over_independent": "Chapter 53 toy difficulty function (A-1045, tag c); no software was measured",
    "data.decay_error_per_2min_clock": "Chapter 53 decay-correction error for an invented clock error and the F-18 half-life from the book data (A-1046, tag c; half-life tag a)",
    "audit.zero_acceptance_n": "Chapter 53 sample size for an invented defect rate and confidence (A-1047, tag c); equals Chapter 37 wilks.n_95_95_first_order, a consistency, not a check",
    "trace.recall_share_one_raw_lot": "Chapter 53 reachability on an invented genealogy graph (A-1046, tag c)",
    "shared.unmitigated_ratio": "Chapter 53 conditional-probability arithmetic on invented demand mix and channel q (A-1040, A-1041, tag c)",
}


# [start: build]
def build() -> dict:
    V = json.load(open(os.path.join(ROOT, "companion", "ch53", "expected", "valid.json"), encoding="utf-8"))
    out = {}
    q = V["q_channel"]

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m",
                    "source": SOURCES.get(key, SRC), "retrieved": RETRIEVED}

    put("vote.channel_unavailability", q, "1",
        f"lam_DU {c.LAM_DU:.2e}/h times T/2 with T = {c.T_PROOF:.0f} h, plus lam_DD {c.LAM_DD:.2e}/h times repair {c.MTTR:.0f} h (A-1040, A-1041)")
    put("vote.miss_1oo2_beta", V["m_1oo2_b"], "1",
        f"probability that a 1oo2 vote gives no command on demand, on that channel with beta = {c.BETA} (Chapter 5, tag c); floor beta q = {c.BETA * q:.3e}")
    put("vote.miss_2oo3_beta", V["m_2oo3_b"], "1",
        f"same for 2oo3 with beta = {c.BETA}; independent value {V['m_2oo3_i']:.3e}")
    put("spurious.rate_1oo2_per_a", V["s_1oo2"], "1/a",
        f"exact rate of entering the state 'command given', lam_S = {c.LAM_S:.1e}/h, repair {c.MTTR:.0f} h, {c.HOURS_PER_YEAR:.0f} h per year")
    put("spurious.rate_2oo3_per_a", V["s_2oo3"], "1/a",
        "same inputs for 2oo3; 1oo2 / 2oo3 = %.0f" % (V["s_1oo2"] / V["s_2oo3"]))
    put("setpoint.srss_2sigma_au", V["sp_srss2"], "a.u.",
        f"SRSS of seven independent 2-sigma terms; linear sum {V['sp_lin']} a.u.; AL = {c.SP['al_au']} a.u. (invented variable)")
    put("setpoint.linear_over_srss", V["sp_lin"] / V["sp_srss2"], "1",
        "linear sum over SRSS of the same seven terms")
    put("setpoint.window_au", V["sp_tsp"] - c.SP["normal_max_au"], "a.u.",
        f"level AL - CSA - r D = {V['sp_tsp']:.4f} a.u. minus normal maximum {c.SP['normal_max_au']} a.u.; invented variable, no setpoint of any facility")
    put("software.failure_free_demands", V["sw_n0"], "1",
        f"ceil(ln(1-C)/ln(1-p)) with p = {c.SW['target_pfd']} and C = {c.SW['confidence']}")
    put("software.joint_over_independent", V["sw_joint"] / V["sw_indep"], "1",
        f"E[theta^2] / E[theta]^2 for a hard-region mass {c.SW['hard_region_mass']}; Monte Carlo {V['sw_joint_mc']:.4e}, standard error {V['sw_joint_se']:.2e}")
    put("data.decay_error_per_2min_clock", V["ds_err_2min"], "1",
        f"1 - exp(-ln2 dt/T_half) for dt = {c.DS['clock_error_min']} min and F-18 from the book data; first order is 0.63 percent higher")
    put("audit.zero_acceptance_n", V["gov_n"], "1",
        f"smallest n with (1-p)^n <= 1-C, p = {c.GV['audit_defect_rate']}, C = {c.GV['audit_confidence']}; Chapter 37 key value {V['gov_wilks']:.0f}")
    put("trace.recall_share_one_raw_lot", V["we3_wl1_share"], "1",
        "fraction of the 8 vials reached from raw lot WL1 on the invented genealogy graph; RUN2 alone reaches %.3f" % V["we3_run2_share"])
    put("shared.unmitigated_ratio", V["shared_ratio"], "1",
        f"shared control and protection sensor against separate sensors, unmitigated demand probability {V['shared_unm']:.4e} against {V['sep_unm']:.4e}")
    return out
# [end: build]


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    for k, v in d.items():
        print(f"{k:<40} {v['value']:.5g} {v['unit']}")
