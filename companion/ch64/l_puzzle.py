r"""Chapter 64, the opening puzzle (A-1276): two walls, twenty clean pieces against sixty with two bad ones.

At most how many bad pieces are left under the concrete (a counting rule), how many on the average (this needs
an assumption on how walls differ), what twenty more measurements change, and what stands when every input,
the eye of the inspector and the number of finds are varied.  Raw strings only."""
import random

import common as c
import model as m
from common import Report

P = c.OPN
N, NE, KE, NW, KW, X = P["N"], P["n_east"], P["k_east"], P["n_west"], P["k_west"], P["extra"]
BASE = dict(NE=N, nE=NE, kE=KE, NW=N, nW=NW, kW=KW, x=X, sE=1.0, sW=1.0)


def world(NE, nE, kE, NW, nW, kW, x, sE, sW):
    """Bounds on what is left, now and after x more pieces of one wall, none of them bad."""
    nE, nW = min(nE, NE), min(nW, NW)
    return dict(E=m.at_most_left(NE, nE, kE, sE), W=m.at_most_left(NW, nW, kW, sW),
                Enew=m.at_most_left(NE, min(NE, nE + x), kE, sE), Wnew=m.at_most_left(NW, min(NW, nW + x), kW, sW),
                Eagain=m.at_most_left(NE, nE, kE, m.two_looks(sE, 0.0)))


CLAIMS = {
    "more may be left in the east": lambda r: r["E"] > r["W"],
    "at least twice as many": lambda r: r["E"] >= 2 * r["W"],
    "twenty new pieces lower the east bound more than the west bound": lambda r: r["E"] - r["Enew"] > r["W"] - r["Wnew"],
    "twenty new pieces in the east lower its bound more than the same twenty again": lambda r: r["Enew"] < r["Eagain"],
}
SETS = [("sees every bad piece", 1.0, 1.0), ("sees 0.7 to 1 of the bad, own value per wall", 0.7, 1.0)]


def draw(rnd, f, lo):
    u = lambda x: max(1, round(x * (1 + rnd.uniform(-f, f))))
    dk = 1 if f <= 0.25 else 2
    return dict(NE=u(N), nE=u(NE), kE=rnd.randint(0, 1), NW=u(N), nW=u(NW), kW=max(0, KW + rnd.randint(-dk, dk)), x=u(X),
                sE=rnd.uniform(lo, 1.0), sW=rnd.uniform(lo, 1.0))


def shares(f, lo, n):
    rnd = random.Random(P["vary_seed"])
    cnt = dict.fromkeys(CLAIMS, 0)
    for _ in range(n):
        r = world(**draw(rnd, f, lo))
        for t, g in CLAIMS.items():
            cnt[t] += g(r)
    return {t: k / n for t, k in cnt.items()}


def main():
    r = Report()
    w = world(**BASE)
    r.line("Two walls of 120 pieces: 20 measured, 0 bad; 60 measured, 2 bad and put right (A-1276)")
    r.kv("east: at most left", w["E"], "d")
    r.kv("west: at most in the wall, left", f"{m.at_most(N, NW, KW)}, {w['W']}")
    r.line()
    r.table(["bad M", "east: 0 of 20", "west: 2 or fewer of 60"],
            [[M, m.seen_or_fewer(0, N, M, 20), m.seen_or_fewer(2, N, M, 60)] for M in (5, 7, 8, 9, 10, 11, 14, 15, 16)], ["d", ".4f", ".4f"])
    r.line()
    r.line("the three terms of the west wall")
    from math import comb
    for M in (9, 10):
        r.line(f"  M = {M}: " + "  ".join(f"{comb(M, i) * comb(N - M, NW - i) / comb(N, NW):.4f}" for i in range(3)))
    r.line()
    r.line("twenty more measurements, no bad piece among them: at most left (east, west)")
    r.kv("nothing", f"{w['E']}, {w['W']}")
    r.kv("the same twenty of the east again", f"{w['Eagain']}, {w['W']}")
    r.kv("twenty new ones in the west", f"{w['E']}, {w['Wnew']}")
    r.kv("twenty new ones in the east", f"{w['Enew']}, {w['W']}")
    r.line()
    r.line("an inspector who recognises only a share s of the bad pieces: at most left")
    rows = []
    for s in P["see"]:
        v = world(**{**BASE, "sE": s, "sW": s})
        rows.append([s, v["E"], v["W"], v["Eagain"], v["Enew"], v["Wnew"]])
    r.table(["s", "east", "west", "same 20 again", "20 new east", "20 new west"], rows, [".1f", "d", "d", "d", "d", "d"])
    r.line()
    s = 0.7
    exact = 0
    while sum(comb(exact + 1, i) * comb(N - exact - 1, NE - i) / comb(N, NE) * (1 - s) ** i * m.hyper_p_none(N - NE, exact + 1 - i, X)
              for i in range(min(exact + 1, NE) + 1)) >= 0.05:
        exact += 1
    r.kv("first look with 0.7, then a perfect tool: same 20, 20 new east", f"{m.at_most_left(N, NE, 0)}, {exact}")
    r.line("finds in the west (of 60) for which its bound is still below 15")
    r.line("  " + "  ".join(f"{k}:{m.at_most_left(N, NW, k)}" for k in range(0, 10)))
    r.line("pieces measured in the west, with two finds")
    r.line("  " + "  ".join(f"{n}:{m.at_most_left(N, n, KW)}" for n in (30, 35, 40, 45, 50, 60)))
    r.line()
    r.line("mean number left (east, west); walls differ from each other with correlation rho")
    rows = []
    for mean in P["prior_mean"]:
        rows.append([mean] + [f"{m.expected_left(N, NE, KE, mean, q):.1f}, {m.expected_left(N, NW, KW, mean, q):.1f}" for q in P["prior_rho"]])
    r.table(["mean share"] + [f"rho {q}" for q in P["prior_rho"]], rows, [".2f", "", "", "", ""])
    r.kv("every number of bad pieces equally likely beforehand", f"{(N - NE) / (NE + 2):.1f}, {(N - NW) * (KW + 1) / (NW + 2):.1f}")
    r.kv("the two crews: upper 95 % value of the share, 0 of 20, 2 of 60", f"{m.cp_upper(0, 20, .95):.3f}, {m.cp_upper(2, 60, .95):.3f}")
    pub = {}
    for i, (name, lo, _) in enumerate(SETS):
        S = [shares(f, lo, P["vary_n"] // 4) for f in P["vary"]]
        r.line()
        r.line(f"All inputs varied at once, {P['vary_n'] // 4} cases, {name}")
        r.table(["statement", "10 %", "25 %", "50 %"], [[t[:44]] + [s[t] for s in S] for t in CLAIMS], ["", ".3f", ".3f", ".3f"])
        for j, t in enumerate(CLAIMS):
            for f, s in zip(P["vary"], S):
                pub[f"pz_{i}_{j}_{round(100 * f)}"] = s[t]
    r.line("finds in the east: 0 or 1; in the west: 2 plus or minus 1 (10 and 25 %), plus or minus 2 (50 %)")
    r.line("the last statement cannot fail with a perfect inspector: it is a theorem, not a finding")
    r.line()
    r.line("The other aim: bad pieces found tonight, mean of twenty new pieces, mean share 0.02 (east, west)")
    a, b = N - NE, N - NW
    for q in (0.0001, 0.05):
        e, w_ = (m.expected_left(N, *x, .02, q) for x in ((NE, KE), (NW, KW)))
        r.kv(f"  correlation {q}: left; found tonight", f"{e:.2f}, {w_:.2f}; {X * e / a:.2f}, {X * w_ / b:.2f}")
    r.line("  twenty new in the east, finds 0, 1, 2, 3: at most left " + ", ".join(str(m.at_most_left(N, NE + X, k)) for k in range(4)))
    r.line()
    r.line("What a plan decided after the first result does to the rule (worst case over all numbers of bad pieces)")
    (e2, i, j), (e1, i1, j1) = m.plan_errors(N, NE, N, NW, X)
    r.kv("  tonight's plan: at least one of two sentences false", f"{e2:.4f} at {i}, {j}")
    r.kv("  tonight's plan: sentence on the east false", f"{e1:.4f} at {i1}")

    def worst(n, conf=.95):
        U = [m.at_most(N, n, k, conf=conf) for k in range(n + 1)]
        return max(sum(comb(M, k) * comb(N - M, n - k) for k in range(n + 1) if n - k <= N - M and U[k] < M) / comb(N, n) for M in range(N + 1))
    r.kv("  two walls, numbers fixed before: at least one false", f"{1 - (1 - worst(NE)) * (1 - worst(NW)):.4f}")
    r.kv("  one in forty for each wall: at least one false", f"{1 - (1 - worst(NE, .975)) * (1 - worst(NW, .975)):.4f}")
    r.kv("  one in forty for each wall: at most left", f"{m.at_most_left(N, NE, KE, conf=.975)}, {m.at_most_left(N, NW, KW, conf=.975)}")
    r.line()
    r.line("By hand: one fraction per step")
    p, row = m.hyper_p_none(N, 10, NE), []
    for M in range(10, 17):
        row.append(f"{M}: {p:.4f}")
        p *= (N - NE - M) / (N - M)
    r.line("  east, from 10 bad: " + "  ".join(row))
    for M in (9, 10):
        t = m.hyper_p_none(N, M, NW)
        f1 = NW * M / (NW - M + 1)
        f2 = (NW - 1) * (M - 1) / (2 * (NW - M + 2))
        r.line(f"  west, {M} bad: {t:.4f}, times {f1:.2f} = {t * f1:.4f}, times {f2:.2f} = {t * f1 * f2:.4f}; sum {t * (1 + f1 * (1 + f2)):.4f}")
    r.save(c.out("l_puzzle"))
    c.publish(pz_east=w["E"], pz_west=w["W"], pz_p15=m.seen_or_fewer(0, N, 15, 20), pz_p9=m.seen_or_fewer(2, N, 9, 60), **pub)


if __name__ == "__main__":
    main()
