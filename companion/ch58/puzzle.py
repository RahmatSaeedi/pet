r"""The puzzle of Chapter 58, tested before any text was written.

A batch holds N germ units.  A sample of v mL is drawn at random from V mL and tested; the test is
perfect and its answer is there in one minute.  Two claims are tried against changed inputs and
against changed FORMS (clumps, a dirty day or person, a biased sample, a test that misses growth):
  C1  the instant test stops fewer than one in ten of the batches that hold one unit
  C2  going from n_open to n_closed hand steps leaves fewer contaminated batches at the patient than
      the instant test does (both compared with the same start)
Not modelled as an input that can change C1 or C2: number of media-fill units, batches per year.
Raw strings only."""
import itertools
import json
import math
import os
import random

import common as c
import model as m
from homayoun.report import Report, ROOT

S, I = c.STE, c.INT
F0 = S["sample_mL"] / S["batch_mL"]
BASE = {"f": F0, "n1": I["n_open"], "n2": I["n_closed"], "p": I["p_per_intervention"],
        "units": 3000, "batches": I["batches_per_year"]}
SEED, CASES = 20261224, 20000


def whole(x):
    """A number of interventions is a whole number of at least one (halves go up)."""
    return max(1, int(math.floor(x + 0.5)))


def grid(d, N):
    """The 81 cases of the four inputs that can change the answer: (C1 holds, C2 holds, cases)."""
    a = b = n = 0
    for sf, s1, s2, sp in itertools.product((1 - d, 1.0, 1 + d), repeat=4):
        f, n1, n2, p = BASE["f"] * sf, whole(BASE["n1"] * s1), whole(BASE["n2"] * s2), BASE["p"] * sp
        a += 1.0 - miss(f, N) < 0.1
        b += m.p_any(n2, p) < m.p_any(n1, p) * miss(f, N)
        n += 1
    return a, b, n


def geo(mean):
    """Chance that all units of one event miss the sample: number spread geometrically, 1, 2, 3 ..."""
    return lambda f: (1.0 / mean) * (1.0 - f) / (1.0 - (1.0 - 1.0 / mean) * (1.0 - f))


KINDS = [("one", lambda f: 1.0 - f), ("mean3", geo(3)), ("mean10", geo(10)), ("mean50", geo(50)),
         ("tenth_many", lambda f: 0.9 * (1.0 - f)), ("half_many", lambda f: 0.5 * (1.0 - f))]


def draws(kind_miss, d, rng):
    """Share of CASES drawn cases in which the plan leaves fewer contaminated batches than the test."""
    win = low = 0
    for _ in range(CASES):
        u = [1 + d * (2 * rng.random() - 1) for _ in range(4)]
        f, n1, n2, p = BASE["f"] * u[0], whole(BASE["n1"] * u[1]), whole(BASE["n2"] * u[2]), BASE["p"] * u[3]
        left = m.p_left(n1, p, kind_miss(f))
        win += m.p_any(n2, p) < left
        low += 1.0 - left / m.p_any(n1, p) < 0.1
    return 100.0 * win / CASES, 100.0 * low / CASES


def bad_days(q, M):
    """Per 1000: (test, plan, both) when a share q of the days puts M units in EVERY batch."""
    f, p = BASE["f"], BASE["p"]
    t = (1 - q) * m.p_left(BASE["n1"], p, 1 - f) + q * miss(f, M)
    pl = (1 - q) * m.p_any(BASE["n2"], p) + q
    bo = (1 - q) * m.p_left(BASE["n2"], p, 1 - f) + q * miss(f, M)
    return 1000 * t, 1000 * pl, 1000 * bo


def turn_day(M):
    """Share of bad days from which the test leaves fewer than the plan (linear in q)."""
    t0, p0, _ = bad_days(0.0, M)
    t1, p1, _ = bad_days(1.0, M)
    return (t0 - p0) / ((t0 - p0) + (p1 - t1))


def tie_units(f, n1, n2, p):
    """Units per batch, as a real number, at which test and plan leave the same number."""
    return math.log(m.p_any(n1, p) / m.p_any(n2, p)) / -math.log(1.0 - f)


def miss(f, N):
    """Share of batches with N units that pass a perfect test of the sampled share f."""
    return (1.0 - min(f, 1.0)) ** N


def crossover_N(f, n1, n2, p):
    N = 1
    while m.p_any(n1, p) * miss(f, N) > m.p_any(n2, p):
        N += 1
    return N


def main():
    r = Report()
    r.line("The instant test, base case")
    p1, p2 = m.p_any(BASE["n1"], BASE["p"]), m.p_any(BASE["n2"], BASE["p"])
    r.kv("sampled share of the batch", F0, ".3f")
    r.kv("contaminated per 1000, open work", 1000 * p1, ".1f")
    r.kv("at the patient, after instant test", 1000 * p1 * miss(F0, 1), ".1f")
    r.kv("contaminated per 1000, closed work", 1000 * p2, ".1f")
    r.kv("factor of the process change", p1 / p2, ".2f")
    r.line()
    r.line("What the test sees when the batch holds N units")
    r.table(["N", "seen", "left of 1000, open+test"],
            [[N, 1 - miss(F0, N), 1000 * p1 * miss(F0, N)] for N in (1, 2, 5, 10, 20, 50, 100, 200)],
            ["d", ".3f", ".2f"])
    r.kv("N where test and process change tie", crossover_N(F0, BASE["n1"], BASE["n2"], BASE["p"]), "d")
    r.line()
    out = {"seed": SEED, "cases": CASES}
    r.line("Grid of the four inputs that can change the answer: 3^4 = 81 cases")
    rows = []
    for d in (0.10, 0.25, 0.50):
        for N in (1, 3, 10, 30, 100):
            a, b, n = grid(d, N)
            rows.append([f"{100 * d:.0f} %", N, f"{a}/{n}", f"{b}/{n}"])
    r.table(["change", "N", "C1", "C2"], rows, ["s", "d", "s", "s"])
    lo, hi = 1e9, 0.0
    for sf, s1, s2, sp in itertools.product((0.5, 1.0, 1.5), repeat=4):
        x = tie_units(BASE["f"] * sf, whole(BASE["n1"] * s1), whole(BASE["n2"] * s2), BASE["p"] * sp)
        lo, hi = min(lo, x), max(hi, x)
    out.update(tie=tie_units(BASE["f"], BASE["n1"], BASE["n2"], BASE["p"]), tie_lo=lo, tie_hi=hi)
    r.kv("units per batch at the tie; range at 50 %", f"{out['tie']:.1f}; {lo:.1f} to {hi:.1f}")
    k = next(k for k in range(1, 14) if m.p_any(BASE["n1"] - k, BASE["p"]) < p1 * (1 - F0))
    out.update(one_less=1000 * m.p_any(BASE["n1"] - 1, BASE["p"]))
    r.kv("steps to remove before the plan beats the test", k, "d")
    r.kv("contaminated per 1000 with 13 steps", out["one_less"], ".2f")
    solve = lambda target: 1 - (1 - target) ** (1 / BASE["n2"])
    out.update(risk_test=solve(p1 * (1 - F0)) / BASE["p"], risk_today=solve(p1) / BASE["p"])
    r.kv("riskier new steps: tie with test, with today", f"{out['risk_test']:.2f}, {out['risk_today']:.2f}")
    r.line()
    r.line(f"Random test: f, n1, n2, p drawn; {CASES} per cell, seed {SEED}")
    rng = random.Random(SEED)
    rows, out["draws"] = [], {}
    for nm, km in KINDS:
        cells = [draws(km, d, rng) for d in (0.10, 0.25, 0.50)]
        left = 1000 * m.p_left(BASE["n1"], BASE["p"], km(F0))
        out["draws"][nm] = {"left": left, "plan": [x[0] for x in cells], "low": [x[1] for x in cells]}
        rows.append([nm, left] + [x[0] for x in cells] + [x[1] for x in cells])
    r.table(["units", "left", "C2 10", "C2 25", "C2 50", "C1 10", "C1 25", "C1 50"], rows, ["s"] + [".2f"] * 7)
    r.line()
    r.line("Bad days (5 % of days) that contaminate every batch, with 14 or 3 steps")
    rows, out["bad"] = [], {}
    for M in c.SIZ["bad_day_units"]:
        t, pl, bo = bad_days(I["q_common"], M)
        out["bad"][str(M)] = [t, pl, bo, 100 * turn_day(M)]
        rows.append([M, t, pl, bo, 100 * turn_day(M)])
    r.table(["units", "test", "plan", "both", "test wins from %"], rows, ["d", ".1f", ".1f", ".1f", ".1f"])
    db = math.log2(out["tie"])
    out["doublings"], out["grow_min"] = db, db * c.SIZ["doubling_min"]
    r.kv("doublings from one to the tie; minutes", f"{db:.1f}; {out['grow_min']:.0f}")
    r.line("  a week of 13 batches, all contaminated; chance that at least one test grows:")
    out["week"] = {str(M): 1 - miss(F0, 13 * M) for M in (1, 10, 100)}
    r.line("  " + ", ".join(f"{k} units {v:.3f}" for k, v in out["week"].items()))
    r.line()
    r.line("Changed forms")
    rng = random.Random(58)
    n = 200000
    f = F0
    # clumps: N units sit in k independent clumps, the test sees a clump or not
    for N, k in ((10, 1), (10, 3), (50, 1), (50, 5)):
        r.line(f"  N = {N} in {k} clump(s): seen {1 - miss(f, k):.3f}; independent {1 - miss(f, N):.3f}")
    hit = sum(any(rng.random() < f for _ in range(3)) for _ in range(n)) / n
    se = (hit * (1 - hit) / n) ** 0.5
    r.line(f"  Monte Carlo, 3 clumps: {hit:.4f}, se {se:.4f}, n = {n}")
    r.line("  common cause: with chance q the day is dirty and p is p_c in every step")
    q, pc = I["q_common"], I["p_common"]
    for qq, pcc in ((0.0, pc), (q, pc), (q, 0.2), (q, 0.9), (0.02, 1.0)):
        a = (1 - qq) * m.p_any(BASE["n1"], BASE["p"]) + qq * m.p_any(BASE["n1"], pcc)
        b = (1 - qq) * m.p_any(BASE["n2"], BASE["p"]) + qq * m.p_any(BASE["n2"], pcc)
        r.line(f"  q {qq:.2f} p_c {pcc:.2f}: open {1000 * a:6.1f} closed {1000 * b:6.1f} per 1000, factor {a / b:.2f}")
    ok = tot = 0
    wins = 0
    for _ in range(20000):
        qq, pcc = rng.random() * 0.5, 10 ** (-3 + 3 * rng.random())
        pb = 10 ** (-4 + 2 * rng.random())
        a = (1 - qq) * m.p_any(BASE["n1"], pb) + qq * m.p_any(BASE["n1"], pcc)
        b = (1 - qq) * m.p_any(BASE["n2"], pb) + qq * m.p_any(BASE["n2"], pcc)
        ok += b <= a
        wins += b < a * (1 - f)
        tot += 1
    r.line(f"  random mixtures: closed <= open {ok}/{tot}; beats test {wins}/{tot}")
    r.line("  biased sample, one unit, sampled place k times as likely; share seen:")
    r.line("  " + ", ".join(f"k={k}: {min(1, k * f):.2f}" for k in (0, 0.5, 1, 2, 3, 5)))
    r.line("  test that grows only 7 of 10 units: " + f"{0.7 * f:.3f} instead of {f:.3f}")
    r.line()
    r.line("What a year of evidence bounds (alpha = 0.05)")
    b700 = m.zero_failure_bound(700, 0.05)
    r.kv("700 clean tests: seen-rate bound", b700, ".5f")
    r.kv("same, batches holding one unit", b700 / f, ".3f")
    r.kv("media fill, 3000 whole units", m.zero_failure_bound(3000, 0.05), ".5f")
    r.save(c.out("puzzle"))
    with open(os.path.join(ROOT, "companion", "ch58", "expected", "puzzle.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
    c.publish(puzzle_seen_one=f, puzzle_factor=p1 / p2, puzzle_year_bound=b700 / f)


if __name__ == "__main__":
    main()
