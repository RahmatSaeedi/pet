r"""Chapter 63, the opening puzzle (A-1257): five reviewers, a hundred planted faults, one more check.

The remedies, the change of every input by 10, 25 and 50 per cent alone and together, the change of the
form of the model (chance of being seen that differs from fault to fault; faults that no kind of check
looks for), and the values at which the answer turns.  Every number is the mean of a full run of the exercise on a
new set of drawings with the same kinds of faults in the same shares.  Raw strings only."""
import math
import random

import common as c
import model as m
from homayoun.report import Report

P = c.OPN
BASE = dict(p_in=P["p_in"], q=P["q_between"], p_btw=P["p_between"], other_btw=P["other_between"],
            other_in=P["other_in"], n=P["n"])
NAMES = [("same", "a sixth of the same kind"), ("train", "all five better, 0.6 -> 0.7"),
         ("other", "one check of the other kind"), ("swap", "one of the five replaced by it")]
CLAIMS = {
    "other kind better than a sixth of the same": lambda r: r["other"] < r["same"],
    "  ... removes at least twice as many": lambda r: r["left"] - r["other"] >= 2 * (r["left"] - r["same"]),
    "other kind better than training": lambda r: r["other"] < r["train"],
    "replacing one of five better than five alike": lambda r: r["swap"] < r["left"],
    "replacing one better than adding a sixth": lambda r: r["swap"] < r["same"],
    "most of what is left lies between drawings": lambda r: r["between"] > r["inside"],
    "left more than twice the product of records": lambda r: r["left"] > 2 * r["product"],
    "sixth finds under half its record of the rest": lambda r: r["next_share"] < 0.5 * r["record"],
    "training better than a sixth": lambda r: r["train"] < r["same"],
    "other kind better than training for both kinds": lambda r: r["other"] < r["train_both"],
}


def world(named=1.0, rho=0.0, **kw):
    v = {**BASE, **kw}
    r = m.review_world(**v, better=P["better"], named=named, rho=rho)
    # training that also raises the chance for faults between drawings, 0.1 -> 0.2
    t = m.review_world(**{**v, "p_btw": min(0.99, v["p_btw"] + P["better_between"])}, better=P["better"], rho=rho)
    return {**r, "train_both": t["train"]}


def shares(frac, rho=0.0, named_from=1.0, n=None):
    rnd = random.Random(P["vary_seed"])
    cnt = dict.fromkeys(CLAIMS, 0)
    n = n or P["vary_n"]
    for _ in range(n):
        v = {k: BASE[k] * (1 + rnd.uniform(-frac, frac)) for k in BASE}
        v["n"] = max(2, round(v["n"]))
        r = world(named=rnd.uniform(named_from, 1.0), rho=rho, **v)
        for t, f in CLAIMS.items():
            cnt[t] += f(r)
    return {t: k / n for t, k in cnt.items()}


def flip(f, lo, hi):
    """Smallest x in [lo, hi] for which f(x) holds, f false at lo and true at hi."""
    for _ in range(60):
        x = 0.5 * (lo + hi)
        lo, hi = (lo, x) if f(x) else (x, hi)
    return hi


def turns():
    better = lambda r: r["other"] < r["same"]
    return dict(other_btw=flip(lambda x: better(world(other_btw=x)), 0.0, 0.6),
                named=flip(lambda x: better(world(named=x)), 0.0, 1.0),
                q=flip(lambda x: better(world(q=x)), 0.0, 0.1),
                n=next(k for k in range(1, 9) if better(world(n=k))))


def forms_of_the_model(r, w):
    """One exercise scatters; opposite talents; a chance spread without kinds."""
    N, n = P["n_faults"], BASE["n"]
    a, b = (1 - BASE["p_in"]) ** n, (1 - BASE["p_btw"]) ** n
    nb = round(N * BASE["q"])
    r.kv("scatter (sd) of the number left in one exercise", math.sqrt((N - nb) * a * (1 - a) + nb * b * (1 - b)), ".2f")
    x = w["product"]
    r.kv("chance of 7 or more left if all faults were alike", 1 - sum(math.comb(N, k) * x ** k * (1 - x) ** (N - k) for k in range(7)), ".4f")
    r.kv("training for both kinds of faults: left", 100 * w["train_both"], ".2f")
    r.line("two reviewers with opposite talents: 0.9 and 0.1 on one half of the faults,")
    r.line("0.1 and 0.9 on the other half")
    r.kv("  left of 100, product of what each leaves", f"{100 * (.5 * .1 * .9 + .5 * .9 * .1):.1f}, {100 * .5 * .5:.1f}")
    r.kv("one check of each kind: left, product", f"{100 * ((1 - BASE['q']) * (1 - BASE['p_in']) * (1 - BASE['other_in']) + BASE['q'] * (1 - BASE['p_btw']) * (1 - BASE['other_btw'])):.1f}, "
         f"{100 * (1 - w['record']) * (1 - (1 - BASE['q']) * BASE['other_in'] - BASE['q'] * BASE['other_btw']):.1f}")
    # the same five checks, then a sixth or the other kind on what they left: which leaves fewer in one exercise?
    pm = lambda n_, k, x: math.comb(n_, k) * x ** k * (1 - x) ** (n_ - k)

    def two(i, j, u, v):
        d = [0.0] * (i + j + 1)
        for k in range(i + 1):
            for l in range(j + 1):
                d[k + l] += pm(i, k, u) * pm(j, l, v)
        return d
    less = same = 0.0
    for i in range(0, 13):
        for j in range(0, nb + 1):
            g = pm(N - nb, i, a) * pm(nb, j, b)
            o, x6 = two(i, j, 1 - BASE["other_in"], 1 - BASE["other_btw"]), two(i, j, 1 - BASE["p_in"], 1 - BASE["p_btw"])
            less += g * sum(o[k] * sum(x6[k + 1:]) for k in range(len(o)))
            same += g * sum(y * z for y, z in zip(o, x6))
    r.kv("one exercise: other kind leaves fewer than a sixth, as many", f"{less:.3f}, {same:.3f}")
    out = [100 * m.miss_all(w["record"], k, 0.17) for k in range(1, 7)]
    r.line("chance spread without separate kinds: left after 1 ... 6 checks")
    r.line("    " + " ".join(f"{v:.1f}" for v in out))


def main():
    r = Report()
    w = world()
    r.line("A hundred faults, five checks drawing by drawing (A-1257)")
    r.kv("record of each reviewer", w["record"], ".3f")
    r.kv("left if the records are multiplied", 100 * w["product"], ".2f")
    r.kv("left in this model", 100 * w["left"], ".2f")
    r.kv("  of these between drawings", 100 * w["between"], ".2f")
    r.kv("share of the rest found by a sixth", w["next_share"], ".4f")
    r.line()
    r.table(["remedy", "left", "removed"], [[t, 100 * w[k], 100 * (w["left"] - w[k])] for k, t in NAMES], ["", ".2f", ".2f"])
    r.line()
    forms_of_the_model(r, w)
    r.line()
    r.line("Where 'other kind better than a sixth of the same' turns, one input alone")
    for k, v in turns().items():
        r.kv("  " + {"other_btw": "its chance on faults between", "named": "share of blind faults it looks for",
                     "q": "share of faults between drawings", "n": "first number of checks"}[k], v, ".3f")
    r.line()
    r.line("One input alone, -50 to +50 per cent: where a statement fails")
    for t, f in CLAIMS.items():
        bad = []
        for k in BASE:
            for d in (-.5, -.25, -.1, .1, .25, .5):
                v = {k: BASE[k] * (1 + d)}
                if k == "n":
                    v[k] = round(v[k])
                if not f(world(**v)):
                    bad.append(f"{k}{100 * d:+.0f}")
        r.line(f"{t.strip()}:")
        for i in range(0, max(1, len(bad)), 4):
            r.line("    " + (" ".join(bad[i:i + 4]) or "holds everywhere"))
    pub = {}
    forms = [("same form", 0.0, 1.0)] + [(f"chance differs, rho {x}", x, 1.0) for x in P["shape_rho"]] + [("part of the blind faults nobody looks for", 0.0, 0.0)]
    for i, (name, rho, nf) in enumerate(forms):
        S = [shares(f, rho, nf) for f in P["vary"]]
        r.line()
        r.line(f"All inputs at once, {P['vary_n']} cases, {name}")
        r.table(["statement", "10 %", "25 %", "50 %"], [[t] + [s[t] for s in S] for t in CLAIMS], ["", ".3f", ".3f", ".3f"])
        for j, t in enumerate(CLAIMS):
            for f, s in zip(P["vary"], S):
                pub[f"pz_{i}_{j}_{round(100 * f)}"] = s[t]
    r.save(c.out("l_puzzle"))
    c.publish(pz_left=w["left"], pz_product=w["product"], **pub)


if __name__ == "__main__":
    main()
