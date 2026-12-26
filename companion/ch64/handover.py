r"""Chapter 64 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic (tag m);
each note is GENERATED from the variables that compute the value and names each input's tag.  Inputs
(register group build64, A-1260 ... A-1275, tag c) are not published here.  NO code criterion, NO
acceptance limit and NO strength grade appears.  Raw strings only."""
import json
import math
import os

import common as c
import model as m
from common import ROOT

JSON = os.path.join(ROOT, "companion", "ch64", "expected", "handover.json")
SRC = "Chapter 64 teaching models (register group build64, A-1260 ... A-1275, tag c; no code or standard was opened)"
RET = c.RET


def build():
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC, "retrieved": RET}

    S, Q, WP, H = c.SMP, c.Q, c.WP, c.HD
    conf = S["conf"]
    n1 = S["n_measured"][0]
    put("sample.upper_bound_zero_defects", m.cp_upper(0, n1, conf), "fraction",
        f"exact binomial one-sided {conf:.0%} upper bound on the defect fraction after 0 defects in n = {n1} independent items (A-1265, c)")
    put("sample.n_for_bound_zero_defects", m.n_for_bound(S["bounds"][0], conf, 0), "count",
        f"smallest n with 0 defects bounding the fraction by {S['bounds'][0]} at {conf:.0%} (A-1265, c)")
    N = S["N_installed"]
    put("sample.finite_population_upper_defects", m.hyper_upper_M(N, n1, 0, conf), "count",
        f"largest number of out-of-tolerance items among N = {N} not rejected at {conf:.0%} after 0 found in n = {n1}, hypergeometric (A-1265, c)")
    nq = Q["n_coupons"][1]
    put("qual.posterior_competent_after_pass", m.posterior_competent(Q["prior_competent"], Q["p_fail_competent"], Q["p_fail_poor"], nq), "fraction",
        f"Bayes: prior competent {Q['prior_competent']}, coupon failure {Q['p_fail_competent']} and {Q['p_fail_poor']}, all {nq} coupons passed (A-1260, c)")
    put("qual.passers_mean_defect_rate", m.passers_mean_rate(Q["prior_competent"], Q["p_fail_competent"], Q["p_fail_poor"], nq), "fraction",
        f"posterior-weighted mean per-item failure rate of people who passed {nq} coupons (A-1260, c)")
    pc = WP["p_catch_at_hold"]
    put("wp.units_at_risk_one_hold_per_package", m.units_at_risk(WP["hold_interval"][0], pc), "units",
        f"(h+1)/2 + h(1-p)/p with h = {WP['hold_interval'][0]} units and hold catch probability {pc} (A-1261, c)")
    put("wp.units_at_risk_finest_hold", m.units_at_risk(WP["hold_interval"][-1], pc), "units",
        f"same expression with h = {WP['hold_interval'][-1]} units (A-1261, c); {WP['package_units'] // WP['hold_interval'][-1]} holds per {WP['package_units']}-unit package")
    ps, q, f = H["p_stage"], H["q_common"], H["factor_common"]
    put("hold.escape_independent", m.escape_indep(ps), "fraction", f"product of (1-p_i), p_i = {ps} (A-1262, c)")
    put("hold.escape_common_cause", m.escape_cc(ps, q, f), "fraction", f"mixture, common condition probability {q} cutting each p_i to {f} of its value (A-1262, c)")
    put("hold.stages_needed_common_cause", next(n for n in range(1, 200) if m.escape_cc([0.5] * n, q, f) <= 1e-3), "count",
        f"equal stages of p = 0.5 needed for escape <= 1e-3 with the common-cause mixture (q = {q}, factor {f}; A-1262, c)")
    P, P2 = c.POD, c.POD2
    mu, sx = c.MU_X, c.S_X
    a50, s = P["a50_mm"], P["s_ln"]
    one = m.survivors_closed(mu, sx, a50, s)
    put("pod.survivor_fraction_one_look", one, "fraction",
        f"1 - Phi((ln median - ln a50)/sqrt(s_x^2 + s^2)): flaw median {P['size_median_mm']} mm, s_x {sx}, a50 {a50} mm, s {s} (A-1263, c)")
    ac = P["a_crit_mm"]
    crit = m.survivors_numeric(mu, sx, a50, s, x_lo=math.log(ac))
    put("pod.critical_survivors_per_10000_flaws", 1e4 * crit, "count",
        f"flaws above {ac} mm (classroom value) that survive one look, per 10000 flaws; Simpson integral (A-1263, c)")
    sh = P2["s_hidden"]
    se1 = math.sqrt(s * s - sh * sh)
    lo, hi = math.log(ac), mu + 9 * sx
    g_rep = lambda x: m.normal_pdf(x, mu, sx) * m.simpson(lambda h: m.normal_pdf(h, 0.0, sh) * (1 - m.Phi((x + h - math.log(a50)) / se1)) ** 2, -9 * sh, 9 * sh, 200)
    g_sec = lambda x: m.normal_pdf(x, mu, sx) * (1 - m.Phi((x - math.log(a50)) / s)) * (1 - m.Phi((x - math.log(P2["a50_2_mm"])) / P2["s_ln_2"]))
    g_nai = lambda x: m.normal_pdf(x, mu, sx) * (1 - m.Phi((x - math.log(a50)) / s)) ** 2
    rep, sec, nai = m.simpson(g_rep, lo, hi, 600), m.simpson(g_sec, lo, hi, 2000), m.simpson(g_nai, lo, hi, 2000)
    put("pod.critical_escape_repeat_over_naive", rep / nai, "ratio",
        f"critical flaws escaping two looks of one method with a shared hidden factor (s_h = {sh}) over the naive independent product (A-1263, A-1264, c)")
    put("pod.critical_escape_repeat_over_second_method", rep / sec, "ratio",
        f"same repeat over a second method of other physics (a50 {P2['a50_2_mm']} mm, s {P2['s_ln_2']}) with its own hidden factor (A-1264, c)")
    C = c.CON
    n6 = C["n_results"][1]
    p, cf, pw = C["p_frac"], C["conf"], C["power"]
    put("fck.k_known_sigma", m.k_known_sigma(p, cf, n6), "ratio",
        f"z_(1-p) + z_conf/sqrt(n), p = {p}, confidence {cf}, n = {n6} results, sigma known (A-1267, c)")
    put("fck.k_unknown_sigma", m.k_unknown_sigma(p, cf, n6), "ratio",
        f"noncentral-t tolerance factor, p = {p}, confidence {cf}, n = {n6} results, sigma estimated (A-1267, c)")
    mult = m.required_margin_sigmas(p, cf, pw, n6)
    sa, st = C["sigma_assumed_MPa"], C["sigma_true_MPa"]
    put("fck.required_mean_margin_sigmas", mult, "ratio",
        f"(required mean - f_ck)/sigma = z_(1-p) + (z_conf + z_power)/sqrt(n); p = {p}, confidence {cf}, power {pw}, n = {n6} (A-1267, c)")
    put("fck.mean_saved_when_sigma_halves", mult * st / 2.0, "MPa",
        f"required-mean margin saved when sigma falls from {st} MPa to {st / 2:g} MPa at the multiplier above (A-1267, c)")
    put("fck.fraction_below_when_sigma_underestimated", m.fraction_below(mult * sa, st), "fraction",
        f"mean chosen for sigma = {sa} MPa, true sigma = {st} MPa; fraction below f_ck = Phi(-margin/sigma_true) (A-1267, c)")
    sm = c.MEAS["sigma_meas_mm"][2]   # the 0.6 mm case of A-1266
    pa, fa, fr = m.accept_probs(c.MEAS["T_mm"], c.MEAS["sigma_process_mm"], sm, c.MEAS["T_mm"])
    put("meas.false_accept_no_guard_band", fa, "fraction",
        f"probability a part is accepted and truly outside +-{c.MEAS['T_mm']} mm; process sd {c.MEAS['sigma_process_mm']} mm, measurement sd {sm} mm (A-1266, c)")
    R = c.REC
    pi_inc = 1 - R["q_record"] ** R["m_types"]
    put("records.p_file_complete", R["q_record"] ** R["m_types"], "fraction",
        f"q^m with q = {R['q_record']} per record and m = {R['m_types']} types (A-1269, c)")
    put("records.p_dossier_complete_clustered", m.bb_p_all_complete(R["N_components"], pi_inc, R["rho"][2]), "fraction",
        f"beta-binomial, N = {R['N_components']} files, intra-class correlation {R['rho'][2]}, same marginal as the independent case (A-1269, c)")
    put("records.audit_n_95_independent", m.audit_n_for_detection(pi_inc, 0.0, 0.95), "count",
        f"files to open at random for a 95 % chance to see one incomplete file, every file incomplete with the same chance (A-1269, c)")
    put("records.audit_n_95_clustered", m.audit_n_for_detection(pi_inc, R["rho"][1], 0.95), "count",
        f"the same, averaged over many lots that differ from each other with correlation {R['rho'][1]}; it says nothing on a random sample of one given lot (A-1269, c)")
    T = c.TRC
    put("trace.p_chain_intact", m.chain_intact(T["L_links"], T["e_link"]), "fraction",
        f"(1-e)^L with L = {T['L_links']} links and e = {T['e_link']} per link (A-1268, c)")
    Nn = c.NCR
    lcl, ucl = m.p_limits(Nn["p0"], Nn["n_sub"])
    sg0 = m.signal_prob(Nn["p0"], Nn["n_sub"], lcl, ucl)
    put("chart.arl0_exact", 1 / sg0, "periods", f"1/alpha, exact binomial, p0 = {Nn['p0']}, n = {Nn['n_sub']} per period, 3-sigma limits (A-1270, c)")
    put("chart.arl_after_shift", 1 / m.signal_prob(Nn["p1"], Nn["n_sub"], lcl, ucl), "periods", f"1/P(signal) when the rate steps to {Nn['p1']} (A-1270, c)")
    W = c.RW
    tot = m.rework_counts(W["N_lot"], W["p_def"], W["s_redefect"], W["adj_per_repair"], W["w_removed_kg"])
    put("rework.retests_per_lot_all_repaired", tot["retests"], "count",
        f"N p (1+adj)/(1-s): N = {W['N_lot']}, p = {W['p_def']}, adj = {W['adj_per_repair']}, s = {W['s_redefect']} (A-1271, c)")
    put("rework.weld_metal_per_lot_all_repaired", tot["metal_kg"], "kg",
        f"repair attempts x {W['w_removed_kg']} kg per attempt for the lot above (A-1271, c)")
    fl = m.lot_flow(W["N_lot"], W["p_def"], W["sample_n"], W["POD_screen"], W["s_redefect"], W["adj_per_repair"], W["w_removed_kg"])
    put("rework.residual_defects_gate_over_screen_all", fl["residual_defects"] / (fl["D"] * (1 - W["POD_screen"])), "ratio",
        f"defects left per lot when a sample of {W['sample_n']} gates the screening, over screening every lot (POD {W['POD_screen']}); A-1271, c")
    O = c.OV
    put("oversight.p_detect_review_sample", m.hyper_detect(O["N_records"], round(O["N_records"] * O["bad_fraction"][2]), O["n_review"][1]), "fraction",
        f"P(a review of n = {O['n_review'][1]} of N = {O['N_records']} records draws at least one of {round(O['N_records'] * O['bad_fraction'][2])} bad ones), hypergeometric (A-1273, c)")
    return out


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    print(len(d), "keys")
