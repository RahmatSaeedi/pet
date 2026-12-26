r"""Chapter 62 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic (tag
m); each note is generated from the variables that compute the value and names each input's tag.
Inputs (register group procure62, A-1220 ... A-1235, tag c) are not published here.  Nothing is a
price, a contract term, a limit, a design value or an adequacy claim.  Raw strings only."""
import json
import math
import os

import common as c
import model as m
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch62", "expected", "handover.json")
SRC = "Chapter 62 teaching models (register group procure62, A-1220 ... A-1235, tag c)"
RET = c.RET


def build():
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC, "retrieved": RET}

    res, L, order = m.cpm(c.TASKS)
    cd = c.CH["delay_cost_cu_per_day"]
    put("chain.length_days", L, "d", f"forward-backward pass over the {len(c.TASKS)} activities of A-1220 (c)")
    put("chain.float_days.foundation", res["foundation"]["TF"], "d",
        "total float of the site foundation: latest start minus earliest start on the A-1220 network (c)")
    put("chain.float_days.second_package", res["b_receive"]["TF"], "d",
        "float of the second package's receipt, shared by its four activities b_design to b_receive (A-1220, c)")
    cut = m.project_length_with(c.TASKS, "manufacture", -40.0)
    put("chain.days_recoverable_by_cutting_manufacture", L - cut, "d",
        f"project length {L:.0f} d minus the length after cutting manufacture by 40 d ({cut:.0f} d): capped by the second package's float (A-1220, c)")
    VJ = json.load(open(os.path.join(ROOT, "companion", "ch62", "expected", "valid.json"), encoding="utf-8"))
    put("chain.mean_length_days_random_durations", VJ["chain_mc_mean"], "d",
        f"Monte Carlo mean, n = {int(VJ['chain_mc_n'])}, se {VJ['chain_mc_se']:.2f} d, durations lognormal with log-sd {c.CH['dur_logsd']} about the planned values (A-1220, c)")
    items, T0 = c.ITEMS, c.DL["due_days"]
    q, D = c.CC["q_shock"], c.CC["shock_days"]
    put("delivery.p_all_in_by_due_date_independent", m.p_all_independent(items, T0), "fraction",
        f"product of {len(items)} lognormal distribution functions at T = {T0:.0f} d (A-1222, c)")
    put("delivery.p_all_in_by_due_date_shared_cause", m.p_all_common(items, T0, q, D), "fraction",
        f"mixture: shock probability {q}, {D:.0f} d added to every item, T = {T0:.0f} d (A-1222 c, A-1223 c)")
    put("delivery.p_product_of_marginals_shared_cause", m.p_all_product_of_marginals(items, T0, q, D), "fraction",
        "product of the marginal probabilities that ignores the shared cause; BELOW the joint value (A-1222 c, A-1223 c)")
    pmc = m.late_count_pmf_common(items, T0, q, D)
    put("delivery.p_two_or_more_late_shared_cause", sum(pmc[2:]), "fraction",
        f"from the late-count distribution under the shared shock, T = {T0:.0f} d (A-1222 c, A-1223 c)")
    Tq = m.solve_bisect(lambda T: m.p_all_independent(items, T) - 0.90, 50.0, 1000.0)
    put("delivery.date_for_90_percent_independent", Tq, "d",
        "date by which the whole package is in with probability 0.90, independent items, by bisection (A-1222, c)")
    CT = c.CT
    u = m.best_share(CT["k_effort"], CT["rho_risk"], CT["sigma"])
    put("contract.best_contractor_share", u, "fraction",
        f"1/(1 + k rho sigma^2) with k {CT['k_effort']}, rho {CT['rho_risk']}, sigma {CT['sigma']} (A-1224, c); a property of a teaching model, not a contract term")
    put("contract.owner_cost_at_best_share", m.owner_cost(u, CT["C0"], CT["sigma"], CT["k_effort"], CT["rho_risk"]), "cu",
        f"owner's expected payment at that share, C0 = {CT['C0']:.0f} cu (A-1224, c)")
    RS = c.RS
    gaps, ovl, rows_sum = m.gaps_overlaps(RS["matrix"])
    put("design.expected_undetected_errors_as_assigned", m.expected_undetected(rows_sum, RS["p_error"], RS["d_detect"]), "count",
        f"{len(gaps)} requirements with no owner and {len(ovl)} with several; error probability {RS['p_error']}, detection {RS['d_detect']} per reviewer (A-1225, c)")
    docs = c.VD["docs"]
    ec = [m.expected_lateness(p, n, s) * k for _, p, n, s, k in docs]
    put("vendor_data.total_expected_cost", sum(ec), "cu", f"sum over {len(docs)} documents of expected days late times cost per day (A-1226, c), normal delivery day")
    put("vendor_data.top_document_share", max(ec) / sum(ec), "fraction", "share of the expected cost carried by the single worst document (A-1226, c)")
    LL = c.LL
    nm, price, q_, R_, lead = LL["items"][1]
    need, frz, car = LL["need_day"], LL["freeze_day"], LL["carry_rate_per_year"]
    flt = need - lead
    gain = m.early_gain_days(frz, flt) * cd
    put("long_lead.break_even_change_probability.item_B", (gain - price * car * frz / 365.0) / R_, "fraction",
        f"(gain - carry)/R for {nm}: float at day-0 order {flt:.0f} d, gain {gain:.2f} cu, price {price:.0f} cu, R {R_:.0f} cu (A-1221 c, A-1220 c); for this item ALONE: with the other items of the package also late, ordering it early gains nothing")
    BD = c.BD
    S = [m.score_price_ratio(BD["price"]), BD["technical"], m.score_min_better(BD["delivery_days"]), BD["record"]]
    V = m.weighted(S, BD["weights"])
    o = sorted(range(4), key=lambda i: -V[i])
    cols = list(zip(*S))
    put("bids.ratio_rule_gap_points", V[o[0]] - V[o[1]], "points",
        f"first minus second ({BD['names'][o[0]]} and {BD['names'][o[1]]}) under the price-ratio rule, weights {BD['weights']} (A-1227, c)")
    put("bids.price_weight_at_tie", m.crossing_weight(cols[o[0]], cols[o[1]], BD["weights"], 0), "fraction",
        f"price weight at which the top two tie, the others rescaled; base {BD['weights'][0]} (A-1227, c)")
    rstar = m.solve_bisect(lambda r_: c.life_cost(3, r_) - c.life_cost(1, r_), 0.0, 0.5)
    put("bids.tco_tie_discount_rate", rstar, "1/a", f"rate at which bids S and Q have equal total cost of ownership over {BD['life_years']} a; REAL rate; the years of operation begin at the opening, {365 * c.OPEN_YEARS:.0f} d after the contract (A-1220, A-1227, A-1228, c)")
    MB = c.MB
    pen = MB["extra_days_make"] * MB["delay_cost_cu_per_day"]
    qs = m.breakeven_Q(MB["F_make"], MB["v_make"], MB["F_buy"], MB["v_buy"], pen)
    put("make_buy.break_even_quantity", qs, "units", f"(F_make + penalty - F_buy)/(v_buy - v_make), penalty {pen:.2f} cu (A-1229, c)")
    put("make_buy.p_make_cheaper", m.p_make_cheaper(qs, MB["Q_median"], MB["Q_logsd"]), "fraction",
        f"P(Q > Q*) with Q lognormal, median {MB['Q_median']:.0f}, log-sd {MB['Q_logsd']} (A-1229, c)")
    QL = c.QL
    put("qualification.p_unsuitable_given_pass", m.posterior_bad_given_pass(QL["pi_bad"], QL["s_reject_bad"], QL["f_reject_good"]), "fraction",
        f"Bayes: prior {QL['pi_bad']}, rejects an unsuitable supplier with {QL['s_reject_bad']}, a suitable with {QL['f_reject_good']} (A-1230, c)")
    put("qualification.audit_break_even_cost", m.audit_breakeven_cost(QL["pi_bad"], QL["s_reject_bad"], QL["f_reject_good"], QL["F_failure"], QL["G_fallback_premium"]), "cu",
        f"pi s F - (pi s + (1-pi) f) G with F {QL['F_failure']:.0f} cu, G {QL['G_fallback_premium']:.0f} cu (A-1230, c)")
    SP = c.SP
    n_, c_ = m.find_plan(SP["p1"], SP["alpha"], SP["p2"], SP["beta"])
    put("lot.designed_plan_sample_size", n_, "count", f"smallest n over c = 0, 1, 2, ...: alpha <= {SP['alpha']} at p1 = {SP['p1']}, beta <= {SP['beta']} at p2 = {SP['p2']} (A-1231, c)")
    put("lot.designed_plan_acceptance_number", c_, "count", "the c belonging to that n (A-1231, c)")
    put("lot.zero_defect_bound_45", m.upper_bound(45, 0, SP["alpha"]), "fraction",
        f"1 - alpha^(1/n) at n = 45, alpha = {SP['alpha']}; the Chapter 58 relation (A-1231, c)")
    IF = c.IF
    put("interfaces.pairs_without_grouping", m.pairs(24), "count", "N(N-1)/2 for the 24-package case of A-1232 (c)")
    put("interfaces.pairs_with_best_grouping", m.group_interfaces(24, 6), "count",
        f"6 groups of 4, one lead each: 6 x 6 inside + 15 between (A-1232, c); continuous optimum G* = {m.best_groups_continuous(24):.3f}")
    SR = c.SR
    mu = SR["n_units"] * SR["lam_per_year"] * SR["lead_years"]
    k_ = 1
    acc = m.pois_pmf(0, mu)
    while acc < SR["target"]:
        acc += m.pois_pmf(k_, mu)
        k_ += 1
    put("spares.count_for_target", k_, "count", f"smallest S with P(K < S) >= {SR['target']}, K ~ Poisson(n lambda L = {mu:.3f}); n {SR['n_units']}, lambda {SR['lam_per_year']}/a, L {SR['lead_years']} a (A-1234, c; Chapter 66 basis)")
    return out


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    print(len(d), "keys")
