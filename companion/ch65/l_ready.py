r"""Lessons g-score, g-gate, g-raters, h-decision: weighted scores, gates, a panel of raters and the go
decision (A-1291 ... A-1293).  Chapter 5 owns the weighted sum and its weight sensitivity; this program
adds the gate, the panel scatter and the asymmetric loss.  Raw strings only."""
import math

import common as c
import model as m
from common import Rep as Report

CT, PN, DC, MC = c.CT, c.PN, c.DC, c.MC
MAIN = __name__ == "__main__"
W = CT["weights"]
GI = [CT["ids"].index(g) for g in CT["gate_ids"]]


# [start: gate]
def decide(scores):
    """Weighted total, threshold test, gate test and the verdict."""
    tot = sum(w * s for w, s in zip(W, scores))
    ok_sum = tot >= CT["go_threshold"]
    ok_gate = all(scores[i] >= CT["gate_min"] for i in GI)
    return tot, ok_sum, ok_gate, ok_sum and ok_gate
# [end: gate]


def score():
    r = Report()
    r.line("eight criteria, two cases (A-1291)")
    r.kv("weights sum to", sum(W), ".2f")
    rows = []
    for i, k in enumerate(CT["ids"]):
        rows.append([k, W[i], CT["scores_case_a"][i], CT["scores_case_b"][i],
                     W[i] * CT["scores_case_a"][i], W[i] * CT["scores_case_b"][i]])
    r.table(["crit", "w", "case A", "case B", "w*A", "w*B"], rows,
            ["", ".2f", ".0f", ".0f", ".2f", ".2f"])
    r.line()
    for nm, sc in (("A", CT["scores_case_a"]), ("B", CT["scores_case_b"])):
        tot, a, b, v = decide(sc)
        r.line(f"case {nm}")
        r.kv("  weighted total", tot, ".2f")
        r.kv("  threshold", CT["go_threshold"], ".0f")
        r.kv("  clears the threshold", a)
        r.kv("  clears every gate", b)
        r.kv("  verdict", "go" if v else "no-go")
        r.kv("  lowest score", min(sc))
        g = math.prod(s ** w for w, s in zip(W, sc))
        r.kv("  weighted geometric mean", g, ".2f")
    r.line()
    iRP = CT["ids"].index("RP")
    iOI = CT["ids"].index("OI")
    r.kv("weight of RP over weight of OI", W[iRP] / W[iOI], ".2f")
    sb = list(CT["scores_case_b"])
    need = CT["gate_min"] - sb[iRP]
    r.kv("RP points case B lacks at the gate", need, ".0f")
    r.kv("weighted total after lifting RP to the gate",
         m.weighted(W, [*sb[:iRP], CT["gate_min"], *sb[iRP + 1:]]), ".2f")
    r.kv("OI points that offset one lost RP point", W[iRP] / W[iOI], ".2f")
    r.line()
    r.line("how far the weighted total sits above the threshold")
    for nm, sc in (("A", CT["scores_case_a"]), ("B", CT["scores_case_b"])):
        r.kv(f"  case {nm} margin", m.weighted(W, sc) - CT["go_threshold"], ".2f")
    if MAIN:
        r.save(c.out("l_score"))


def gate():
    r = Report()
    r.line("random weights around the base weights, Dirichlet (Chapter 5 form)")
    r.line("P(go) = share of weight draws that clear the threshold (and the gates)")
    n = MC["n"]
    rows = []
    for kappa in (50, 10):
        for nm, sc in (("A", CT["scores_case_a"]), ("B", CT["scores_case_b"])):
            ps = m.p_go_random_weights(W, sc, GI, CT["gate_min"], CT["go_threshold"],
                                       kappa, n, MC["seed"], gated=False)
            pg = m.p_go_random_weights(W, sc, GI, CT["gate_min"], CT["go_threshold"],
                                       kappa, n, MC["seed"], gated=True)
            rows.append([kappa, nm, ps, math.sqrt(ps * (1 - ps) / n), pg])
    r.table(["kappa", "case", "P(sum ok)", "se", "P(go gated)"], rows,
            ["d", "", ".4f", ".4f", ".4f"])
    r.kv("draws per cell", n)
    r.line()
    r.line("a threshold that moves: case A total and case B total against it")
    rows = []
    for thr in (70, 75, 80, 85):
        rows.append([thr, m.weighted(W, CT["scores_case_a"]) >= thr,
                     m.weighted(W, CT["scores_case_b"]) >= thr])
    r.table(["threshold", "A clears", "B clears"], rows, ["d", "", ""])
    r.line()
    r.line("the gate removes compensation: one criterion at 40, all others at 90")
    base = [90] * 8
    rows = []
    for i, k in enumerate(CT["ids"]):
        sc = list(base)
        sc[i] = 40
        tot, a, b, v = decide(sc)
        rows.append([k, tot, a, b, "go" if v else "no-go"])
    r.table(["crit at 40", "total", "sum ok", "gate ok", "verdict"], rows,
            ["", ".2f", "", "", ""])
    r.line()
    nsum = sum(1 for row in rows if row[2])
    ngo = sum(1 for row in rows if row[4] == "go")
    r.kv("single shortfalls the weighted sum alone accepts", nsum)
    r.kv("single shortfalls the gated rule accepts", ngo)
    r.line()
    r.line("a gate minimum that moves: verdicts of A and B and single shortfalls accepted")
    rows = []
    for gm in (50, 60, 61, 70, 80, 90, 91, 95):
        va = all(CT["scores_case_a"][i] >= gm for i in GI) and m.weighted(W, CT["scores_case_a"]) >= CT["go_threshold"]
        vb = all(CT["scores_case_b"][i] >= gm for i in GI) and m.weighted(W, CT["scores_case_b"]) >= CT["go_threshold"]
        n_acc = 0
        for i in range(len(CT["ids"])):
            sc = [90] * 8
            sc[i] = 40
            if all(sc[j] >= gm for j in GI) and m.weighted(W, sc) >= CT["go_threshold"]:
                n_acc += 1
        rows.append([gm, "go" if va else "no-go", "go" if vb else "no-go", n_acc])
    r.table(["gate min", "case A", "case B", "of 8 accepted"], rows, ["d", "", "", "d"])
    if MAIN:
        r.save(c.out("l_gate"))


def raters():
    r = Report()
    thr = PN["threshold"]
    sn, sb, ss = PN["sigma_rater"], PN["sigma_bias"], PN["sigma_shared"]
    r.line("panel mean of rater scores (A-1292)")
    r.kv("noise sd", sn, ".1f", "points")
    r.kv("personal bias sd", sb, ".1f", "points")
    r.kv("shared bias sd", ss, ".1f", "points")
    r.kv("threshold", thr, ".0f")
    r.kv("sd of one rater around the truth", math.sqrt(sn ** 2 + sb ** 2), ".3f")
    r.line()
    r.line("standard error of the panel mean (independent raters)")
    rows = []
    for nr in PN["scan_raters"]:
        se = math.sqrt((sn ** 2 + sb ** 2) / nr)
        se_sh = math.sqrt((sn ** 2 + sb ** 2) / nr + ss ** 2)
        se_cal = math.sqrt((PN["scan_sigma"][1] ** 2 + sb ** 2) / nr)
        rows.append([nr, se, se_sh, se_cal])
    r.table(["raters", "se", "se + shared", "se noise 4"], rows,
            ["d", ".3f", ".3f", ".3f"])
    r.line()
    r.line(f"P(panel mean >= {thr}) when the true score is below it")
    rows = []
    nmc = PN["mc_n"]
    for gap in PN["true_gap_points"]:
        t = thr - gap
        p = m.p_panel_passes(t, thr, PN["raters"], sn, sb)
        psh = m.p_panel_passes(t, thr, PN["raters"], sn, sb, ss)
        p1 = m.p_panel_passes(t, thr, 1, sn, sb)
        rows.append([gap, p1, p, psh])
    r.table(["true gap", "1 rater", "5 raters", "5 + shared"], rows,
            ["d", ".4f", ".4f", ".4f"])
    r.line()
    gap = PN["true_gap_points"][1]
    pe, se = m.panel_mc(thr - gap, thr, PN["raters"], sn, sb, nmc, MC["seed"], ss)
    r.kv("simulated P, gap 5, 5 raters, shared bias", pe, ".4f")
    r.kv("histories", nmc)
    r.kv("standard error of that share", se, ".4f")
    r.kv("closed form for the same cell",
         m.p_panel_passes(thr - gap, thr, PN["raters"], sn, sb, ss), ".4f")
    r.line()
    r.line("raters needed so that P(pass | true gap 5) <= 0.05")
    for sd_n in (sn, PN["scan_sigma"][1]):
        for nr in range(1, 200):
            if m.p_panel_passes(thr - 5, thr, nr, sd_n, sb) <= 0.05:
                r.kv(f"  noise sd {sd_n:.0f}, no shared bias", nr)
                break
    n_sh = next((nr for nr in range(1, 5000)
                 if m.p_panel_passes(thr - 5, thr, nr, sn, sb, ss) <= 0.05), None)
    r.kv("  with shared bias 3 and noise 8", n_sh)
    r.kv("  se floor of any panel (shared bias alone)", ss, ".1f", "points")
    r.kv("  P at the floor (infinite panel)", 1 - m.Phi(5.0 / ss), ".4f")
    r.kv("  with shared bias 3 and gap 3, any panel at the floor", 1 - m.Phi(3.0 / ss), ".4f")
    if MAIN:
        r.save(c.out("l_raters"))


def decision():
    r = Report()
    rho, w = DC["loss_ratio_per_week"], DC["cycle_weeks"]
    r.line("go now or wait one more review cycle (A-1293)")
    r.kv("loss ratio per week of delay", rho, ".3f")
    r.kv("cycle length", w, ".0f", "weeks")
    r.kv("break-even gain in P(ready)", rho * w, ".3f")
    r.kv("P(ready) now", DC["p_ready_now"], ".2f")
    r.line()
    rows = []
    for pa in DC["p_ready_after"]:
        rows.append([pa, pa - DC["p_ready_now"],
                     m.wait_worth_it(DC["p_ready_now"], pa, rho, w)])
    r.table(["P after", "gain", "wait pays"], rows, [".2f", ".2f", ""])
    r.line()
    r.line("expected loss in units of the loss of a premature launch")
    rows = []
    for pa in DC["p_ready_after"]:
        rows.append([pa, 1 - DC["p_ready_now"], rho * w + (1 - pa)])
    r.table(["P after", "go now", "wait one cycle"], rows, [".2f", ".3f", ".3f"])
    r.line()
    r.line("break-even loss ratio per week for each cycle gain")
    for pa in DC["p_ready_after"]:
        r.kv(f"  P after {pa}", (pa - DC["p_ready_now"]) / w, ".4f")
    r.line()
    pb = DC["open_b_p_bite"]
    r.line("conditional go with open class-B items")
    rows = []
    for k in range(len(pb) + 1):
        rows.append([k, m.p_any_bite(pb[:k])])
    r.table(["items left", "P(at least one bites)"], rows, ["d", ".5f"])
    r.kv("sum of the probabilities (union bound)", sum(pb), ".3f")
    r.kv("exact for all five", m.p_any_bite(pb), ".5f")
    r.kv("union bound minus exact", sum(pb) - m.p_any_bite(pb), ".5f")
    if MAIN:
        r.save(c.out("l_decision"))


if __name__ == "__main__":
    score()
    gate()
    raters()
    decision()
