r"""Chapter 67 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic (tag m);
each note is GENERATED from the variables that compute the value and names each input's tag.  Inputs
(register group govern67, A-1320 ... A-1339, tag c) are not published here.  The keys keep the names of the first draft;
the duties behind them are neutral ones (documents, meetings, exercises on paper).  Raw strings only."""
import json
import math
import os

import common as c
import model as m
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch67", "expected", "handover.json")
SRC = "Chapter 67 teaching models (register group govern67, A-1320 ... A-1339, tag c; no framework document was opened)"
RET = c.RET


def build():
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC, "retrieved": RET}

    G = c.GR
    w, n, tau, E = G["w"], G["n"], G["tau"], G["E_total"][1]
    e, mu, act = m.allocate(w, n, tau, E)
    eu = m.uniform_alloc(n, E)
    put("grading.uniform_over_optimum_exposure", m.exposure(w, n, tau, eu) / m.exposure(w, n, tau, e), "ratio",
        f"what remains with an equal split over what remains with the best split, law exp(-e/tau); 3 to 70 when law and inputs vary; w = {w}, n = {n}, tau = {tau}, E = {E:g} effort units (A-1320, c)")
    put("grading.effort_step_first_second", e[0] - e[1], "effort unit",
        f"tau ln(w1/w2) per item with all three grades active; tau = {tau}, w1/w2 = {w[0] / w[1]:.4g} (A-1320, c)")
    C = c.CA
    put("categ.decades_for_wrong_side_5pct", 1.6448536269514722 * c.SIG_CAT / math.log(10), "decades",
        f"z(0.95) sigma_ln / ln 10, assessment uncertainty factor {C['sigma_factor']} (A-1321, c)")
    rows = [(k, *m.misgrade_rates(C["edges"], c.SIG_CAT, k, C["c_lo"], C["c_hi"])) for k in C["k_values"]]
    kbest = min(rows, key=lambda x: C["cost_under"] * x[1] + C["cost_over"] * x[2])
    put("categ.best_conservative_factor", kbest[0], "ratio",
        f"k minimising {C['cost_under']:g} P(under) + {C['cost_over']:g} P(over) over a log-uniform population on [{C['c_lo']}, {C['c_hi']:g}] among {C['k_values']} (A-1321, c)")
    gs = c.SE["grade_sets"]
    put("sets.graded_share_of_uniform", m.element_instances(gs, n) / (len(c.SE["elements"]) * sum(n)), "fraction",
        f"element instances with sets of sizes {[len(x) for x in gs]} over everyone at the top grade; counts {n} (A-1322, A-1320, c)")
    A = c.AS
    lam, cost, L = A["lam_per_year"], A["review_cost"], A["loss_scale"]
    put("assure.interval_for_target_mean", m.interval_for_target(lam, A["target_mean"]), "a",
        f"longest interval with mean effectiveness >= {A['target_mean']}; lambda = {lam}/a (A-1323, c)")
    put("assure.best_interval_exact", m.best_interval(lam, cost, L), "a",
        f"minimum of L(1 - m(T)) + c/T, m the mean share of valid entries; lambda = {lam}/a, c = {cost}, L = {L} (A-1323, c)")
    I = c.IF
    E0 = I["n_S"] * I["n_P"] * I["q0"]
    put("interface.expected_conflicts", E0, "count", f"n_S n_P q = {I['n_S']} x {I['n_P']} x {I['q0']} (A-1324, c)")
    put("interface.left_after_joint_reviews", m.remaining_after(E0, I["r_joint"], len(I["stages"])), "count",
        f"E0 (1-r)^s, r = {I['r_joint']}, s = {len(I['stages'])} stages (A-1324, c)")
    put("interface.left_after_separate_reviews", m.remaining_after(E0, I["r_joint"] * I["visibility"], len(I["stages"])), "count",
        f"E0 (1-r v)^s, r = {I['r_joint']}, v = {I['visibility']}, s = {len(I['stages'])} (A-1324, c)")
    nc = len(c.PR["classes"])
    put("priority.ordered_share_of_tables", m.transitive_share(nc), "fraction", f"n!/2^(n(n-1)/2) with n = {nc} classes (A-1325, c)")
    H = c.CH
    d = m.form_flow(H["N_changes"], H["phi"], *H["forms"][1], H["c_board"])
    put("change.unrouted_per_year_form_B", d["unrouted"], "count per a",
        f"N phi (1-a)(1-c_board); N = {H['N_changes']}, phi = {H['phi']}, a = {H['forms'][1][0]}, board catch {H['c_board']} (A-1326, c)")
    put("epbasis.sum_of_sources", sum(c.EB["sources"]), "ratio", f"sum of the indices of three documents, each below the border 1; {c.EB['sources']} (A-1327, c)")
    R = c.RO
    kt = R["two_person_roles"]
    ns = [3] * (R["K_roles"] - kt) + [5] * kt
    needs = [1] * (R["K_roles"] - kt) + [2] * kt
    pi = m.p_org_filled(R["a_avail"], ns, needs)
    pl = m.p_org_filled(R["a_low"], ns, needs)
    put("roster.p_all_filled_independent", pi, "fraction", f"a complete meeting: a = {R['a_avail']}, duties {R['K_roles']} of which {kt} need two of five, the rest one of three (A-1328, c)")
    put("roster.p_all_filled_mixture", (1 - R["q_low"]) * pi + R["q_low"] * pl, "fraction",
        f"(1-q) P(all filled | a) + q P(all filled | a_low) with a = {R['a_avail']}, a_low = {R['a_low']}, q = {R['q_low']} (share of thin weeks), "
        f"roles {R['K_roles']} of which {kt} need two of five, the rest one of three (A-1328, c)")
    N, tau_n = c.NO["N_contacts"], c.NO["tau_min"]
    put("notify.last_arrival_binary_tree", max(m.tree_times(N, 2, tau_n)), "min", f"copying of a document, each holder copies for two others in fixed order; not taught in the chapter; N = {N}, tau = {tau_n} min (A-1329, c)")
    put("notify.last_arrival_dynamic", m.greedy_last(N, None, tau_n), "min", f"copying of a document, every holder goes on copying; N = {N}, tau = {tau_n} min (A-1329, c)")
    V = c.CV
    cnt = m.coverage_counts(len(V["functions"]), V["drill_functions"], V["per_year"], V["years"])
    put("cover.fraction_functions_exercised", sum(1 for x in cnt if x) / len(cnt), "fraction",
        f"{len(cnt)} duties of answering a letter, kinds of exercise per year {V['per_year']}, {V['years']} years (A-1330, c)")
    P, Ef = c.CL["period_q"], c.CL["effort"]
    off, ld = m.level_offsets(P, Ef)
    put("calendar.peak_aligned", max(m.loads(P, Ef, [0] * len(P), m.lcm_all(P))), "effort unit", f"all obligations start together; periods {P} quarters (A-1331, c)")
    put("calendar.peak_levelled", max(ld), "effort unit", f"best offsets {off}, periods {P} quarters, effort {Ef} (A-1331, c)")
    Lr = c.LE
    put("learn.backlog_fixed_point", m.backlog_fixed_point(Lr["f_new"], Lr["c_close"], Lr["r_recur"]), "count",
        f"open findings just after an exercise, f/(c(1-r)), f = {Lr['f_new']}, c = {Lr['c_close']}, r = {Lr['r_recur']} (A-1332, c)")
    rows_ = c.MX["raci"]
    imp = m.implied_pairs(rows_)
    ag = {tuple(sorted(x)) for x in c.OR["agreements"]}
    bad_rows, _noex = m.raci_check(rows_)
    imp2 = m.implied_pairs(c.MX_FIXED)
    put("pairs.draft_matrix_implied_pairs_covered_share", len(set(imp) & ag) / len(imp), "fraction",
        f"{len(set(imp) & ag)} of {len(imp)} pairs implied by the DRAFT authority matrix, which is deliberately faulty (functions "
        f"{[i + 1 for i, _k in bad_rows]} do not have exactly one A), are covered by the {len(ag)} agreements (A-1333, A-1334, c); "
        f"the repaired matrix (WE 67-1) gives {len(set(imp2) & ag)} of {len(imp2)} = {len(set(imp2) & ag) / len(imp2):.4f} and is NOT published")
    Rl = c.RL
    put("relay.p_intact_free_form", m.p_intact(Rl["loss_free"], Rl["m_fields"], Rl["k_hand"]), "fraction",
        f"(1-l)^(m k), l = {Rl['loss_free']}, m = {Rl['m_fields']}, k = {Rl['k_hand']} (A-1335, c)")
    put("relay.p_intact_standard_with_readback", m.p_intact(Rl["loss_std"], Rl["m_fields"], Rl["k_hand"], Rl["c_readback"]), "fraction",
        f"(1-l(1-c_rb))^(m k), l = {Rl['loss_std']}, c_rb = {Rl['c_readback']}, m = {Rl['m_fields']}, k = {Rl['k_hand']} (A-1335, c)")
    cm = c.CM
    res = m.fsm_checks(cm["states"], cm["events"], cm["holders"], cm["table"])
    put("command.share_cells_defined", len(res["defined"]) / (len(cm["states"]) * len(cm["events"])), "fraction",
        f"{len(res['defined'])} of {len(cm['states']) * len(cm['events'])} state-event cells have a rule (A-1336, c)")
    J = c.JO
    k, cost, path = m.joint_min_cover(len(c.OR["names"]), imp, J["max_orgs"], J["cost_fixed"], J["cost_per_org"], "count")
    put("joint.minimum_exercises", k, "count", f"exact cover of {len(imp)} implied pairs by rooms of at most {J['max_orgs']} organisations (A-1337, c)")
    import l_puzzle as z
    put("joint.exercises_all_pairs", len(m.min_cover_all(7, 4)), "count", "fewest exercises that bring every two of 7 organisations into one room of four at least once (A-1337, A-1338, c)")
    assert min(m.meetings(7, z.SEVEN).values()) == 2 and 2 * m.pair_count(7) == 7 * m.pair_count(4)
    put("joint.exercises_all_pairs_twice", len(z.SEVEN), "count", "fewest exercises that bring every two of 7 organisations into one room of four at least twice: bound 42/6, attained (A-1337, A-1338, c)")
    am = (1 - R["q_low"]) * R["a_avail"] + R["q_low"] * R["a_low"]
    put("roster.p_all_filled_same_mean", m.p_org_filled(am, ns, needs), "fraction",
        f"independent absence with the mean attendance {am:.3f} of the mixture; this, not the key with a = {R['a_avail']}, is the fair partner of the mixture (A-1328, c)")
    return out


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    lines = ["hand-over keys of Chapter 67 (all tag m; snapshot " + RET + ")", ""]
    for k, v in d.items():
        lines.append(f"{k:<46} {v['value']:>14.6g}  {v['unit']}")
    with open(os.path.join(ROOT, "companion", "ch67", "expected", "handover.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print(len(d), "keys")
