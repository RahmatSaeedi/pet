"""WE 7-14 (G): which neutronics method for which HRR question. A
decision record: weighted scores of four method families (A-125, one
weight set for screening and one for design use), then
screening rules taken from the chapter's validity limits (region size in
transport mean free paths, strong absorbers, design vs screening use)."""
from __future__ import annotations

from common import ex
import validity
from homayoun.report import Report

METHODS = ["diffusion_1g", "diffusion_fewgroup_3d", "sn_transport", "monte_carlo"]
SHORT = {"diffusion_1g": "1G diff", "diffusion_fewgroup_3d": "FG diff 3D",
         "sn_transport": "S_N", "monte_carlo": "MC"}


def questions():
    """(id, text, smallest region in its medium's lambda_tr, strong
    absorber, use). Sizes from the validity lesson."""
    lam, rows = validity.solve()
    h2o = {x[0]: x[2] for x in rows}
    c17 = {x[0]: x[4] for x in rows}
    return [("Q1", "bare-core leakage screen", h2o["active height"], False,
             "screen"),
            ("Q2", "thermal flux in the water trap", h2o["plate"], False,
             "design"),
            ("Q3", "worth of a Cd/Hf control blade", h2o["plate"], True,
             "design"),
            ("Q4", "thermal albedo of the graphite", c17["pitch (77 mm)"],
             False, "screen"),
            ("Q5", "Cd-covered target in the trap", h2o["plate"], True,
             "screen")]


# [start: solve]
def allowed(method, smallest_mfp, absorber, use):
    if method == "diffusion_1g":
        return smallest_mfp >= 3 and not absorber and use == "screen"
    if method == "diffusion_fewgroup_3d":   # homogenized cells, no blades
        return not absorber or use == "screen"
    return True                              # transport and Monte Carlo


def solve():
    w, sc = ex("method_weights"), ex("method_scores")
    crit = list(w["screen"])
    total = {u: {m: sum(w[u][c] * s for c, s in zip(crit, sc[m]))
                 for m in METHODS} for u in ("screen", "design")}
    rows = []
    for qid, text, size, absorber, use in questions():
        ok = [m for m in METHODS if allowed(m, size, absorber, use)]
        best = max(ok, key=lambda m: total[use][m])
        rows.append((qid, text, size, absorber, use,
                     ", ".join(SHORT[m] for m in ok), SHORT[best]))
    return crit, w, sc, total, rows
# [end: solve]


def main():
    crit, w, sc, total, rows = solve()
    r = Report()
    r.line("Scores 0-10 and weighted totals for screening and design")
    r.table(["method"] + crit + ["screen", "design"],
            [[SHORT[m]] + sc[m] + [total["screen"][m], total["design"][m]]
             for m in METHODS], ["s"] + ["d"] * len(crit) + [".2f", ".2f"])
    for u in ("screen", "design"):
        r.line(f"{u}: " + ", ".join(f"{c[:5]} {w[u][c]:.2f}" for c in crit))
    r.line()
    r.table(["id", "question", "min mfp", "absorber", "use"],
            [[a, b, c, "yes" if d else "no", e] for a, b, c, d, e, *_ in rows],
            ["s", "s", ".2f", "s", "s"])
    r.line()
    r.table(["id", "allowed methods", "chosen"],
            [[x[0], x[5], x[6]] for x in rows], ["s", "s", "s"])
    r.save("companion/ch07/expected/we14_methods.txt")


if __name__ == "__main__":
    main()
