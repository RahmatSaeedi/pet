r"""Chapter 73, step 3: what people received: base, waiting, referral chain, districts, dispersion."""
import numpy as np

import common as c
import model as m


def mean(x):
    return sum(x) / len(x)


def median(x):
    s, n = sorted(x), len(x)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


B, A = c.RE["waits_before"], c.RE["waits_after"]
STILL, MINW = c.RE["still_waiting"], c.RE["still_min"]


def dist(p):
    return float(np.dot(c.DI["share"], p))


if __name__ == "__main__":
    R = c.Rep()
    M = c.CH["month"]
    R.line("One month, three bases")
    for k in ("came", "booked", "referred"):
        R.kv(f"examined / {k}", f"{M['examined']}/{M[k]} = {M['examined'] / M[k]:.4f}")
    R.line().line("Ten waits before and after (days)")
    for nm, x in (("before", B), ("after", A)):
        R.kv(nm, f"mean {mean(x):.1f}, median {median(x):.1f}, within 14 d {sum(v <= 14 for v in x)}/{len(x)}")
    full = A + [MINW] * STILL
    R.kv("after, with those still waiting", f"mean >= {mean(full):.1f}, median {median(full):.0f}, within 14 d {sum(v <= 14 for v in full)}/{len(full)} = {sum(v <= 14 for v in full) / len(full):.3f}")
    R.line().line("Referral chain")
    P = 1.0
    for s in c.CH["stages"]:
        P *= s
    R.kv("product of the four stages", P, ".5f")
    for i, y in enumerate(("before", "after")):
        L, G, N = c.CH["linked"][i], c.CH["reported"][i], c.CH["referred"]
        lo, hi = m.worst_bounds(G / L, 1 - L / N)
        R.kv(y, f"{G}/{L} = {G / L:.3f} of the linked; bounds {lo:.3f} ... {hi:.3f}")
    R.line().line("Four districts")
    b, a = c.DI["before"], c.DI["after"]
    R.kv("mean", f"{dist(b):.4f} -> {dist(a):.4f}").kv("largest gap", f"{max(b) - min(b):.2f} -> {max(a) - min(a):.2f}")
    R.kv("Gini of the shares", f"{m.weighted_gini(b, c.DI['share']):.4f} -> {m.weighted_gini(a, c.DI['share']):.4f}")
    r = c.RO
    w0, w1 = r["far_before"], r["far_after"]
    S0, S1 = m.mix(r["before"], w0), m.mix(r["after"], w1)
    imp, sh = m.mix_split(r["before"], r["after"], w0, w1)
    R.line().line("Two roads: both better, the mean worse")
    R.kv("mean", f"{S0:.4f} -> {S1:.4f} ({S1 - S0:+.4f}); groups {imp:+.4f}, mix {sh:+.4f}")
    i2, s2 = m.mix_split_old(r["before"], r["after"], w0, w1)
    R.kv("other split: old mix, new shares", f"{i2:+.4f}, {s2:+.4f}", width=36)
    R.kv("far fraction above which it falls", m.mix_threshold(r["after"], S0), ".4f")
    R.kv("fixed old mix", f"{S0:.4f} -> {m.mix(r['after'], w0):.4f}").kv("fixed new mix", f"{m.mix(r['before'], w1):.4f} -> {S1:.4f}")
    R.line().line("Two equal groups: Gini of the share and of the rest")
    for nm, x in (("before", (.8, .5)), ("after", (.95, .7))):
        y = [1 - v for v in x]
        R.kv(nm, f"share {m.weighted_gini(x, (1, 1)):.4f}; rest {m.weighted_gini(y, (1, 1)):.4f}")
    R.save(c.out("l_wait"))
