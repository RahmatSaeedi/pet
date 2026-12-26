r"""Chapter 65 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic (tag m);
each note is GENERATED from the variables that compute the value and names each input's tag.  Inputs
(register group ready65, A-1280 ... A-1294, tag c) are not published here.  NO acceptance criterion, NO
readiness threshold of a facility, NO startup step appears.  Raw strings only."""
import json
import math
import os

import common as c
import model as m
from homayoun.report import ROOT
from l_net import loop, length_of
from l_cover import p_all_verified_exact
from l_ready import decide

JSON = os.path.join(ROOT, "companion", "ch65", "expected", "handover.json")
SRC = ("Chapter 65 teaching models (register group ready65, A-1280 ... A-1294, tag c; "
       "no standard, plan or project record was opened)")
RET = c.RET


def build():
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC,
                    "retrieved": RET}

    ST = c.ST
    res, L, _ = m.cpm([(k, ST["weeks"][k], ST["needs"].get(k, [])) for k in ST["ids"]])
    put("stages.length_weeks", L, "weeks",
        f"longest chain of the six phase lengths {ST['weeks']} (A-1280, c); Chapter 62's critical-path routine")
    put("stages.slack_qualification_weeks", res["QL"]["TF"], "weeks",
        "total float of the qualification phase when it runs beside authorization (A-1280, c)")
    n, e = len(c.SY["ids"]), len(c.SY["supplies"])
    put("system.edge_share_of_pairs", e / (n * (n - 1) / 2), "fraction",
        f"E / (n(n-1)/2) with E = {e} supplier-consumer edges and n = {n} systems (A-1281, c)")
    ex = p_all_verified_exact(c.EV["covers"], c.EV["items"])
    put("evidence.p_all_verified", ex, "fraction",
        f"exact over the 2^{len(c.EV['items'])} item states, {len(c.EV['covers'])} requirements, items "
        f"independent (A-1282, c)")
    put("evidence.p_all_verified_shared_cause", (1 - c.EV["q_shared"]) * ex, "fraction",
        f"the same times (1 - q) with a shared condition of probability q = {c.EV['q_shared']} (A-1282, c)")
    rate, dur = c.VA["change_rate_per_week"], c.VA["duration_days"]
    sm = m.smith_order(list(rate), rate, dur)
    put("validity.expected_invalid_best_order", m.expected_invalid(sm, rate, dur), "count",
        f"sum of 1 - exp(-r age) over {len(rate)} systems in the best single-lane order (A-1283, c)")
    n3 = c.DM["run_length"]
    put("demo.p_pass_run_p_fail_0.20", m.p_pass_run(0.20, n3), "fraction",
        f"(1 - p)^n with p = 0.20 and a run of n = {n3} clean batches (A-1284, c)")
    put("demo.expected_batches_to_run_p_fail_0.10", m.expected_batches_to_run(0.10, n3), "batches",
        f"(1 - s^n)/(p s^n), p = 0.10, n = {n3} (A-1284, c)")
    put("demo.upper_bound_after_run", m.cp_upper(0, n3, c.DM["conf"]), "fraction",
        f"Chapter 64's exact {c.DM['conf']:.0%} upper bound after 0 failures in {n3} batches (A-1284, c)")
    ns = [m.n_for_bound(b, c.RP["conf"], 0) for b in c.RP["stage_bounds"]]
    put("ramp.weeks_carry_over", max(ns) / c.RP["batches_per_week"], "weeks",
        f"{max(ns)} clean batches at {c.RP['batches_per_week']} per week, bounds {c.RP['stage_bounds']} (A-1294, c)")
    Lh, _ = length_of()
    L0, _ = length_of(with_holds=False)
    put("network.length_days_with_holds", Lh, "days",
        f"critical path of the {len(c.system_tasks())}-activity network with witness slots "
        f"{c.NW['witness_slot_day']} (A-1285, c)")
    put("network.length_days_without_holds", L0, "days", "the same network with no witness slot (A-1285, c)")
    put("network.cost_of_holds_days", Lh - L0, "days",
        "length with both holds minus length with none, both from A-1285 (c); not the sum of the holds one at a time")
    mean, sd, Le = loop()
    put("retest.length_days_expected_durations", Le, "days",
        f"CPM with each test's expected duration d + q/(1-q)(rf d + d), rf = {c.RT['rework_fraction']} (A-1286, c)")
    put("retest.mean_length_days_mc", mean, "days",
        f"mean of {c.MC['n']} simulated histories, attempts capped at {c.RT['max_attempts']}, seed "
        f"{c.MC['seed']} (A-1286, A-1295, c)")
    lam, tau, cap = c.FL["lambda0_per_week"], c.FL["tau_weeks"], c.FL["capacity_per_week"]
    put("open.peak_backlog", m.peak_backlog(lam, tau, cap), "count",
        f"tau(lambda0 - c - c ln(lambda0/c)), lambda0 = {lam}, tau = {tau}, c = {cap} (A-1289, c)")
    put("open.clearing_time_weeks", m.clearing_time(lam, tau, cap), "weeks",
        "root of lambda0 tau (1 - exp(-t/tau)) - c t after the peak (A-1289, c)")
    chk = json.load(open(os.path.join(ROOT, "companion", "ch65", "expected", "checks.json"), encoding="utf-8"))
    put("forecast.mean_error_weeks", chk["values"]["fcst"], "weeks",
        f"forecast minus realised clearing week over {c.MC['n'] // 10} simulated projects, "
        f"{c.SE['observed_weeks']} weeks observed (A-1289, A-1290, A-1295, c)")
    sb = c.CT["scores_case_b"]
    tot, a, b, v = decide(sb)
    put("ready.case_b_weighted_total", tot, "points",
        f"sum of w*s over {len(sb)} criteria (A-1291, c); the case clears the threshold "
        f"{c.CT['go_threshold']} but fails a gate")
    pn = c.PN
    put("panel.p_pass_true_gap_5_five_raters_no_shared_bias",
        m.p_panel_passes(pn["threshold"] - 5, pn["threshold"], pn["raters"], pn["sigma_rater"],
                         pn["sigma_bias"]), "fraction",
        f"1 - Phi(gap/se), se = sqrt((s_noise^2 + s_bias^2)/n), {pn['raters']} raters, noise {pn['sigma_rater']}, "
        f"bias {pn['sigma_bias']}, NO shared bias; the chapter's conclusion uses the shared-bias key (A-1292, c)")
    put("panel.p_pass_true_gap_5_five_raters_shared_bias",
        m.p_panel_passes(pn["threshold"] - 5, pn["threshold"], pn["raters"], pn["sigma_rater"],
                         pn["sigma_bias"], pn["sigma_shared"], pn["shared_mean"]), "fraction",
        f"1 - Phi((gap - {pn['shared_mean']})/se), se = sqrt((s_noise^2 + s_bias^2)/n + s_shared^2), {pn['raters']} raters, noise "
        f"{pn['sigma_rater']}, bias {pn['sigma_bias']}, shared bias sd {pn['sigma_shared']} and mean {pn['shared_mean']}: what the report leaves out raises every score (A-1292, c)")
    put("decision.break_even_gain", c.DC["loss_ratio_per_week"] * c.DC["cycle_weeks"], "fraction",
        f"loss ratio per week {c.DC['loss_ratio_per_week']} times a {c.DC['cycle_weeks']}-week cycle (A-1293, c)")
    return out


if __name__ == "__main__":
    h = build()
    for k, v in h.items():
        assert v["note"] and v["source"] and v["retrieved"] and v["tag"] == "m"
    with open(JSON, "w", encoding="utf-8", newline=c.NL) as fh:
        json.dump(h, fh, ensure_ascii=False, indent=1)
    print(f"{len(h)} keys written")
