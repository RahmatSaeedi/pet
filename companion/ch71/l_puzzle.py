r"""The puzzle of Chapter 71: how often does the second option of Chapter 5 come first, and who replaces the first one?
Small case with two criteria (closed forms), the seven rows of Chapter 5 (sampling and a linear programme), and the tests of
what the answer rests on.  The score matrix is read from Chapter 5's own program.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch71/l_puzzle.py"""
import json
import os

import numpy as np
from scipy.optimize import linprog

import common as c
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
S, _, _, _ = c.W3.score_matrix()                 # rows: buy, cyclotron, cyclotron and reactor
w0 = np.array(c.W_BASE)
OPT = ["buy", "cyclotron", "with reactor"]
JUDGED = [2, 3, 4, 5, 6]
N, SEED = 1_000_000, 71001


def first_share(T):
    """Share of the rows of T (n x 3 totals) in which each option is strictly first."""
    return np.bincount(T.argmax(axis=1), minlength=3) / len(T)


def uniform(n, k, rng):
    """Every weighting equally likely: k positive weights that add to one."""
    return rng.dirichlet(np.ones(k), n)


def near(n, half, rng):
    """Each base weight moved on its own by up to +-half of itself, then divided by the sum."""
    W = w0 * (1 + rng.uniform(-half, half, (n, 7)))
    return W / W.sum(axis=1, keepdims=True)


def shifted(n, half, rng, rows=JUDGED):
    """Totals at base weights when each score in `rows` moves on its own by up to +-half (kept inside 0 to 10)."""
    X = np.repeat(S[None], n, axis=0)
    X[:, :, rows] += rng.uniform(-half, half, (n, 3, len(rows)))
    return np.clip(X, 0, 10) @ w0


def best_lead(M, i):
    """Largest lead of option i over the best of the others, over all weightings (linear programme)."""
    k = M.shape[1]
    A = [list(M[j] - M[i]) + [1.0] for j in range(len(M)) if j != i]
    r = linprog([0.0] * k + [-1.0], A_ub=A, b_ub=[0.0] * len(A), A_eq=[[1.0] * k + [0.0]], b_eq=[1.0],
                bounds=[(0, None)] * k + [(None, None)])
    return r.x[-1], r.x[:-1]


def small(m):
    """Two criteria, plans (10, 0), (0, 10) and (m, m): the interval of w in which the middle one is strictly first."""
    lo, hi = 1 - m / 10, m / 10
    return (lo, hi) if hi > lo else None


# [start: exact]
def exact_cyclotron():
    """The share of all weightings with the cyclotron first, WITHOUT random numbers.  Seven independent unit exponentials
    divided by their sum are a uniform weighting; the sign of a difference of totals does not need the division.  The cyclotron is
    first when W > x + y (W: three burden rows, x: breadth, y: strategic) and a R > b C + 3 W - 2 x - 3 y (R reliability, C cost).
    R and C integrate by hand (exponential tails), W by hand (gamma tail); x and y are left to a quadrature."""
    from math import exp
    from scipy.integrate import dblquad
    a, b = S[1, 0] - S[0, 0], S[0, 1] - S[1, 1]
    q = 1 + 3 / a
    tail = lambda t: exp(-q * t) * (t * t / q + 2 * t / q ** 2 + 2 / q ** 3) / 2
    f = lambda y, x: exp(-x * (1 - 2 / a) - y * (1 - 3 / a)) * tail(x + y)
    return dblquad(f, 0, 60, 0, 60, epsabs=1e-12)[0] / (1 + b / a)
# [end: exact]


r = Report()
if MAIN:
    r.line("Two criteria: plans (10,0), (0,10) and (m,m); weight w on the first criterion")
    r.table(["m", "best of the others at w = 0.5", "middle first for w from", "to"],
            [[m_, 5.0, *([f"{x:.1f}" for x in small(m_)] if small(m_) else ("never", "never"))] for m_ in (4, 5, 6, 7, 8)], [".0f", ".1f", "", ""])
    r.line()
    rng = np.random.default_rng(SEED)
    r.line(f"First place, Chapter 5 scores; n = {N}, seed {SEED}")
    rows = []
    U = uniform(N, 7, rng)
    p_all = first_share(U @ S.T)
    rows.append(["all weightings, seven rows", *p_all])
    S5 = np.column_stack([S[:, 0], S[:, 1], S[:, 2], S[:, 3:6].mean(axis=1), S[:, 6]])
    U5 = uniform(N, 5, rng)
    p5 = first_share(U5 @ S5.T)
    rows.append(["all weightings, burden rows joined (5 rows)", *p5])
    near_p = {}
    for h in (0.25, 0.5, 0.75, 1.0):
        near_p[h] = first_share(near(N, h, rng) @ S.T)
        rows.append([f"each base weight +-{h:.0%}", *near_p[h]])
    sh = {}
    for h in (1.0, 2.0, 3.0):
        sh[h] = first_share(shifted(N, h, rng))
        rows.append([f"judged scores +-{h:.0f}, base weights", *sh[h]])
    p_exact = exact_cyclotron()
    sh_all = first_share(shifted(N, 2.0, rng, rows=list(range(7))))
    rows.append(["all seven scores +-2, base weights", *sh_all])
    X = np.repeat(S[None], N, axis=0)
    X[:, :, JUDGED] += rng.uniform(-2, 2, (N, 3, 5))
    p_us = first_share(np.einsum("nij,nj->ni", np.clip(X, 0, 10), uniform(N, 7, rng)))
    rows.append(["judged scores +-2 AND all weightings", *p_us])
    r.table(["what is moved", *OPT], rows, ["", ".5f", ".5f", ".5f"])
    r.line("largest standard error of a share (n above): 0.0005")
    r.kv("cyclotron, all weightings, by integration", p_exact, ".5f")
    r.line()
    lead, w_l = best_lead(S, 1)
    r.kv("largest possible lead of the cyclotron over both others", lead, ".4f")
    r.line("  at weights " + ", ".join(f"{x:.3f}" for x in w_l))
    lead_r, w_r = best_lead(S, 2)
    r.kv("largest possible lead of the option with reactor", lead_r, ".4f")
    r.line()
    # share of the cyclotron's win as a function of its own scores: how many cases of moved scores leave it below 5 %, 10 %
    U2 = uniform(20000, 7, rng)
    for half in (1.0, 2.0):
        cyc, rea, no = [], [], 0
        for _ in range(20000):
            M = S.copy()
            M[:, JUDGED] = np.clip(M[:, JUDGED] + rng.uniform(-half, half, (3, 5)), 0, 10)
            p = first_share(U2 @ M.T)
            cyc.append(p[1]); rea.append(p[2])
        cyc, rea = np.array(cyc), np.array(rea)
        r.line(f"20000 score tables, judged scores moved by up to +-{half:.0f}:")
        r.line("share of all weightings in which the cyclotron is first")
        r.kv("  median", float(np.median(cyc)), ".3f")
        r.kv("  5th and 95th percentile", f"{np.quantile(cyc, .05):.3f} {np.quantile(cyc, .95):.3f}")
        r.kv("  tables with less than 5 %", float((cyc < .05).mean()), ".3f")
        r.kv("  tables where it wins less often than the reactor option", float((cyc < rea).mean()), ".3f")
    r.line()
    # row by row against the average of the two others
    avg = (S[0] + S[2]) / 2
    r.line("cyclotron against the average of the two others, row by row")
    r.table(["row", "average", "cyclotron", "difference", "weight x diff"],
            [[c.CRIT[j], avg[j], S[1, j], S[1, j] - avg[j], w0[j] * (S[1, j] - avg[j])] for j in range(7)],
            ["", ".3f", ".3f", ".3f", ".4f"])
    r.kv("total of the average at base weights", float(avg @ w0), ".4f")
    r.kv("total of the cyclotron", float(S[1] @ w0), ".4f")
    # the necessary condition in group weights
    a, b = S[1, 0] - S[0, 0], S[0, 1] - S[1, 1]
    r.kv("reliability difference, cyclotron minus buy", a, ".4f")
    r.kv("cost difference, buy minus cyclotron", b, ".4f")
    r.kv("ratio: weight of reliability needed per weight of cost", b / a, ".3f")
    W1 = U[(U @ S.T).argmax(axis=1) == 1]
    r.kv("sampled wins of the cyclotron", len(W1), "d")
    r.kv("smallest ratio reliability/cost among them", float((W1[:, 0] / W1[:, 1]).min()), ".3f")
    r.kv("mean weight of reliability among them", float(W1[:, 0].mean()), ".3f")
    r.line()
    # other rules
    r.line("other rules, base weights")
    def pm(M, w, p):
        M = np.maximum(M, 1e-9)
        return np.exp(np.log(M) @ w) if abs(p) < 1e-9 else ((M ** p) @ w) ** (1 / p)
    rows = [["worst row", *S.min(axis=1)]]
    for p in (1, .5, 0, -.5, -1, -2, -4):
        rows.append([f"power mean p = {p:g}", *pm(S, w0, p)])
    r.table(["rule", *OPT], rows, ["", ".3f", ".3f", ".3f"])
    lo, hi = -3.0, 1.0
    f = lambda p: pm(S, w0, p)[1] - max(pm(S, w0, p)[0], pm(S, w0, p)[2])
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    r.kv("p below which the cyclotron is first at base weights", lo, ".3f")
    for h in (1.0, 2.0, 3.0):
        X = np.repeat(S[None], N, axis=0)
        X[:, :, JUDGED] += rng.uniform(-h, h, (N, 3, 5))
        mn = np.clip(X, 0, 10).min(axis=2)
        r.kv(f"worst-row rule, judged scores +-{h:.0f}: cyclotron first", float((mn[:, 1] > np.maximum(mn[:, 0], mn[:, 2])).mean()), ".4f")
    r.line()
    # after a removal
    r.kv("cyclotron minus reactor option, buying present", float((S[1] - S[2]) @ w0), ".4f")
    r.save(c.out("l_puzzle"))
    with open(os.path.join(c.HERE, "expected", "who.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"all7": list(p_all), "all5": list(p5), "near": {str(k): list(v) for k, v in near_p.items()}, "score": {str(k): list(v) for k, v in sh.items()},
                   "both": list(p_us)}, fh, indent=1)
        fh.write("\n")
    c.publish(puz_all_buy=p_all[0], puz_all_cyc=p_all[1], puz_all_rea=p_all[2], puz_5_buy=p5[0], puz_5_cyc=p5[1], puz_5_rea=p5[2], puz_w50_rea=near_p[0.5][2], puz_w50_cyc=near_p[0.5][1], puz_s2_cyc=sh[2.0][1], puz_s2_rea=sh[2.0][2], puz_exact=p_exact, puz_lead=lead, puz_ratio=b / a, puz_p=lo)
