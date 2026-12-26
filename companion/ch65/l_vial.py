r"""The puzzle of Chapter 65: eight systems, ten interfaces, a score of 92, and the first vial (A-1296).

Expected number of working days until the first vial for four named plans.  Every untested interface j has a
fault with probability p_j; a fault met by a whole attempt loses R_j days (1 before the beam, 3 after it); a
test of the interface alone takes t_j days and shows the fault.  Repair and the last, good attempt are the same
in every plan.  The expectation is linear, so it needs no independence of the faults; the chance of a good first
attempt does.  Raw strings only."""
import itertools
import math
import random

import common as c
import model as m
from common import Rep as Report

PZ = c.A("puzzle")
SUB = [j for j in PZ["interfaces"] if j[2] == "sub"]          # tested only with a stand-in
SIDE = [j[3] for j in SUB]                                      # "before" or "after" the beam
P = PZ["p_fault"]            # try 0.15 here
RB, RA = PZ["lost_before_d"], PZ["lost_after_d"]
T, F, G, S = PZ["test_d"], PZ["repair_d"], PZ["good_run_d"], PZ["score_work_d"]
N = len(SUB)


def days(first, p, R, t, fix=F, good=G, extra=0.0, c_=1.0):
    """Expected days; `first` = set of interfaces tested alone before the first whole attempt."""
    e = extra + good
    for j in range(len(p)):
        miss = (1.0 - c_) if j in first else 1.0
        e += p[j] * (fix + miss * R[j]) + (t[j] if j in first else 0.0)
    return e


ALL = set(range(N))
AFTER = {j for j in range(N) if SIDE[j] == "after"}
BEFORE = ALL - AFTER
PLANS = {"score": set(), "now": set(), "all": ALL, "after": AFTER, "before": BEFORE}


def base():
    R = [RA if s == "after" else RB for s in SIDE]
    return {k: days(v, [P] * N, R, [T] * N, extra=S if k == "score" else 0.0) for k, v in PLANS.items()}


def case(rng, w):
    u = lambda: rng.uniform(1 - w, 1 + w)
    p = [min(P * u(), 1.0) for _ in range(N)]
    b, a = RB * u(), RA * u()
    R = [(a if s == "after" else b) for s in SIDE]
    return p, R, [T * u() for _ in range(N)]


def shares(w, n, seed, form="base"):
    rng = random.Random(seed)
    hit = [0, 0, 0]
    lo = hi = None
    for _ in range(n):
        p, R, t = case(rng, w)
        if form == "p_common":                    # one common factor for all fault chances
            f = rng.uniform(1 - w, 1 + w)
            p = [min(P * f, 1.0)] * N
        c_ = rng.uniform(0.5, 1.0) if form == "miss" else 1.0      # the test shows only part of the faults
        if form == "early":                       # a fault met before the beam costs as much as one after it
            R = [R[SIDE.index("after")] * rng.uniform(1 / 3, 1.0) if s == "before" else r for r, s in zip(R, SIDE)]
        d = {k: days(PLANS[k], p, R, t, c_=c_) for k in ("now", "all", "after")}
        hit[0] += d["after"] < d["now"]
        hit[1] += d["after"] < d["all"]
        hit[2] += d["all"] < d["now"]
    return [h / n for h in hit]


def cannot_fail(w):
    """Which of the three results holds for EVERY choice of the inputs within +-w (complete test): each
    interface has its own p and t, the lost days are one number per side.  True: arithmetic, no evidence."""
    lo, hi = 1 - w, 1 + w
    n_a, n_b = len(AFTER), len(BEFORE)
    return [P * lo * RA * lo > T * hi, P * hi * RB * hi < T * lo, P * lo * (n_b * RB + n_a * RA) * lo > N * T * hi]


def crossings():
    """p at which two plans have the same mean, from the linear laws (days without repairs and good run)."""
    b, a, s, k = len(BEFORE) * RB, len(AFTER) * RA, T * N, T * len(AFTER)
    return {"cold = now": G / (b + a - N * RB), "after = now": k / a, "all = now": s / (b + a),
            "cold = after": (k - G) / (N * RB - b)}


def main():
    r = Report()
    sc = PZ["scores"]
    r.kv("systems / interfaces / tested only with a stand-in", f"{len(sc)} / {len(PZ['interfaces'])} / {N}")
    r.kv("before / after the beam", f"{len(BEFORE)} / {len(AFTER)}")
    r.kv("mean score", sum(sc) / len(sc), ".3f")
    r.kv("chance that the first attempt succeeds, independent", (1 - P) ** N, ".4f")
    r.kv("the same if all faults come together (one cause)", 1 - P, ".2f")
    r.kv("p at which the first attempt succeeds half the time", 1 - 0.5 ** (1 / N), ".4f")
    r.line()
    for k, v in base().items():
        r.kv(f"expected days, plan {k}", v, ".2f")
    R = [RA if s == "after" else RB for s in SIDE]
    best = min((days(set(q), [P] * N, R, [T] * N), len(q), q) for z in range(N + 1) for q in itertools.combinations(range(N), z))
    r.kv("best of all 128 sets", f"{best[0]:.2f} {[SUB[j][0] + '>' + SUB[j][1] for j in best[2]]}")
    r.kv("break-even p, before / after", f"{T / RB:.3f} / {T / RA:.3f}")
    r.kv("p at which all = now", T * N / (len(BEFORE) * RB + len(AFTER) * RA), ".4f")
    r.kv("p at which after = all is reached", T / RB, ".3f")
    r.line()
    fixed = F * N * P + G
    r.kv("cold rehearsal first (every stop costs 1 d, one good cold run 1 d)", N * P * RB + G + fixed, ".2f")
    r.kv("  the cold rehearsal is faster than plan after below p", (G - T * len(AFTER)) / (len(BEFORE) * RB - N * RB), ".3f")
    r.line()
    r.line("one input alone (days: now / all / after)")
    for nm, f in (("p", lambda x: ([P * x] * N, R, [T] * N)), ("lost after beam", lambda x: ([P] * N, [RA * x if s == "after" else RB for s in SIDE], [T] * N)),
                  ("lost before beam", lambda x: ([P] * N, [RA if s == "after" else RB * x for s in SIDE], [T] * N)), ("test time", lambda x: ([P] * N, R, [T * x] * N))):
        for x in (0.5, 0.75, 0.9, 1.1, 1.25, 1.5):
            a = f(x)
            r.line(f"  {nm} x {x}: " + " / ".join(f"{days(PLANS[k], *a):.2f}" for k in ("now", "all", "after")))
    r.line()
    n = PZ["mc_n"]
    r.line(f"shares of {n} cases, seed {c.MC['seed']}: after<now, after<all, all<now")
    tab = {}
    for form in ("base", "p_common", "miss", "early"):
        for w in (0.10, 0.25, 0.50):
            tab[(form, w)] = shares(w, n, c.MC["seed"], form)
            r.line(f"  {form:9s} {w:.2f}  " + "  ".join(f"{x:.4f}" for x in tab[(form, w)]))
    for w in (0.10, 0.25, 0.50):
        r.kv(f"  +-{w}: cannot fail (after<now, after<all, all<now)", cannot_fail(w))
    r.line()
    for k, v in crossings().items():
        r.kv("p at which " + k, v, ".3f")
    r.kv("chance that four is faster than at once in one campus", 1 - (1 - P) ** len(AFTER), ".3f")
    lo, hi = 1 - m.cp_upper(7, 10, 0.95), m.cp_upper(3, 10, 0.95)
    r.kv("three faults in ten: p between (one in twenty on each side)", f"{lo:.3f} and {hi:.3f}")
    if __name__ == "__main__":
        r.save(c.out("l_vial"))
    return tab


if __name__ == "__main__":
    main()
