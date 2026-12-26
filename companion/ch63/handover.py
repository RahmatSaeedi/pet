r"""Chapter 63 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic (tag m);
each note is generated from the variables that compute the value and names each input's tag.  Inputs
(register group da63, A-1240 ... A-1258, tag c except A-1242 tag b) are not published here.  Raw strings only."""
import json
import os

import common as c
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch63", "expected", "handover.json")
V = json.load(open(os.path.join(ROOT, "companion", "ch63", "expected", "valid.json"), encoding="utf-8"))
SRC = "Chapter 63 teaching models (register group da63, A-1240 ... A-1258, tag c; A-1242 tag b)"
RET = c.RET
E, CL, CAP, D, MG, GR, TO = c.ESC, c.CLO, c.CAP, c.DOC, c.MRG, c.GRF, c.TOL


def build():
    out = {}

    def put(key, value, unit, note, src=SRC):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": src, "retrieved": RET}

    pc, pb, q = E["p_check"], E["p_blind"], E["q_common"]
    put("escape.mixture_at_reference_n", V["esc_mix5"], "fraction",
        f"escape through n = 5 checks with a shared blind condition: q {q} (A-1240, c), p {pc}, p_blind {pb}; (1 - p)^5 is {V['esc_ind5']:.5f}, the product of five records of 0.55 is {V['pz_product']:.5f}")
    put("escape.checks_needed_mixture", V["esc_n_mix"], "count",
        f"checks to reach escape {E['target']} (A-1240, c) when q = {q}; independent checks need {int(V['esc_n_ind'])}")
    put("escape.catch_correlation", V["esc_rho"], "1",
        f"correlation of two checks' catch events, q {q}, p {pc}, p_blind {pb} (A-1240, c)")
    put("capture.chapman_se_demo", V["cap_se"], "count",
        f"delta-method standard error of n1 n2 / m for {CAP['n1']}, {CAP['n2']}, {CAP['m']} (A-1241, c); exact sd of the Chapman form for N = 60 is {V['cap_exact_sd']:.3f}; built in Chapter 41, not taught here")
    put("closure.factor_per_round", V["clo_factor"], "1",
        f"1 - p (1 - q), p {CL['p_find']}, q {CL['q_fix']} (A-1243, c)")
    put("closure.total_finds_over_R0", 1.0 / (1.0 - CL["q_fix"]), "1",
        f"1 / (1 - q), q {CL['q_fix']} (A-1243, c); branching-process mean of all defects ever found per initial defect")
    put("verification.greedy_minus_exact", V["sc_greedy"] - V["sc_exact"], "count",
        "greedy cover size minus exact minimum on the 24-requirement, 10-activity instance (A-1244, c)")
    put("trace.coverage_requirement_to_test", V["tr_cov_rt"], "fraction",
        f"share of requirements that reach a test through two Boolean products, seed {c.TRC['seed']} (A-1245, c)")
    put("docs.stale_fraction_of_time", V["doc_p"], "fraction",
        f"1 - exp(-r E[D]) for any delay law, r {D['r_per_week']} per week, E[D] {D['tau_weeks']} weeks (A-1246, c); Chapter 41 A-809 corresponds to r E[D] = {V['doc_p41_rtau']:.5f}")
    put("docs.any_holder_stale_fraction", V["doc_any40"], "fraction",
        f"fraction of time at least one of {D['holders']} holders is stale, revisions shared, E[max delay] = tau H_k (A-1246, c); the wrong independent-streams answer is {V['doc_any40_wrong']:.5f}")
    put("baseline.consistent_share", V["bl_ok"] / V["bl_tot"], "fraction",
        f"{int(V['bl_ok'])} consistent of {int(V['bl_tot'])} sets of editions, each edition fits only the listed editions of its sources (A-1247, c)")
    put("merge.overlap_probability", V["mg_exact"], "fraction",
        f"two branches of {MG['n_edit']} edits among {MG['N_files']} files, exact (A-1248, c)")
    put("graph.spectral_radius", V["gr_lambda"], "1",
        f"growth rate of walk counts on the 12-document graph (A-1250, c); not taught in the chapter")
    put("graph.we1_AB_affected", V["we1_pab"], "fraction",
        f"exact over all subsets of the 17 arrows, p_affect {GR['p_affect']} (A-1250, c), change of the shield calculation")
    put("chain.dose_rate_uncertainty", V["ch_u_tot"], "1",
        "relative uncertainty of the rate behind the lead, delta method with the two model errors; inputs: Chapter 32 gammaK.F-18 (m there), Chapter 34 atten.mu_Pb_511keV_total (m there), half-life (a), relative uncertainties (c, A-1251); not taught in the chapter")
    put("tolerance.three_sigma_over_worst", 3 * V["tol_sig"] / V["tol_W"], "1",
        f"3 sigma of eight uniform contributions over their worst-case sum {V['tol_W']:.2f} mm (A-1254, c)")
    put("asbuilt.true_count_estimate", V["ab_N"], "count",
        "Chapman estimate of the true item count from two independent inventories (A-1255, c)")
    put("turnover.admissible_orders", V["tn_nle"], "count",
        "linear extensions of the ten-package prerequisite order (A-1256, c)")
    return out


def main():
    d = build()
    os.makedirs(os.path.dirname(JSON), exist_ok=True)
    with open(JSON, "w", encoding="utf-8", newline=c.NL) as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False, sort_keys=True)
        fh.write(c.NL)
    print(f"handover: {len(d)} keys")


if __name__ == "__main__":
    main()
