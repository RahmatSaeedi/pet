"""The pencil numbers of the other lessons. Output: expected/l_small.txt"""
import itertools
import math
import random
import common as c
from common import Report, m, data


def loops_after(n, e, cut):
    return [g for g in m.scc(n, [x for x in e if tuple(x) not in cut]) if len(g) > 1]


def min_cut(n, e):
    e = [tuple(x) for x in e]
    for k in range(len(e) + 1):
        hits = [s for s in itertools.combinations(e, k) if not loops_after(n, e, set(s))]
        if hits:
            return k, hits


def main():
    r = Report()
    p = c.reg("phases")
    parts, tot = m.phase_rework(p["closed_share"], p["knowledge"], p["fan_out"])
    r.line("100 decisions: closed, wrong, rework")
    for a, k, f, x in zip(p["closed_share"], p["knowledge"], p["fan_out"], parts):
        r.line(f"{100 * a:6.0f}{100 * a * (1 - k):7.1f}{f:5d}{100 * x:8.1f}")
    r.kv("sum", 100 * tot, ".0f")
    q = list(p["closed_share"])
    q[1], q[2] = q[1] - .1, q[2] + .1
    r.kv("ten decisions one phase later", 100 * m.phase_rework(q, p["knowledge"], p["fan_out"])[1], ".0f")
    r.line()
    v = c.reg("vmodel")
    esc, found = m.v_escape(v["inject_share"], v["e_diag"], v["e_off"], [3, 2, 1, 0])
    r.line("V: of 100 faults, found against drawing, architecture, requirement, need")
    r.line("(rows: need and requirement, architecture, detail, build); last: escaped")
    for a, row, e in zip(v["inject_share"], found, esc):
        r.line(f"{100 * a:5.0f} " + " ".join(f"{100 * z:6.2f}" for z in row) + f" {100 * e:6.2f}")
    r.kv("escaped", 100 * sum(esc), ".2f")
    e0, _ = m.v_escape(v["inject_share"], v["e_diag"], 0.0, [3, 2, 1, 0])
    r.kv("escaped if each test sees only its own level", 100 * sum(e0), ".1f")
    r.line()
    r.line("margins, six factors")
    for rho in (0.0, 0.5, 1.0):
        M = m.stack_corr(6, 0.1, rho)
        r.line(f"rho {rho:.1f}  M {M:.3f}  ln M {math.log(M):.4f}  concrete {13.15 * math.log(M):.1f} cm")
    r.kv("one factor", math.exp(m.Z95 * .1), ".3f")

    def phi(z):
        return 0.5 * math.erfc(-z / math.sqrt(2))
    r.kv("chance over the rho 0 margin if rho is 0.5",
         1 - phi(math.log(m.stack_corr(6, 0.1, 0.0)) / (math.log(m.stack_corr(6, 0.1, 0.5)) / m.Z95)), ".3f")
    r.line()
    e2 = math.exp(-15 * (1 - .7 ** 2))
    r.kv("two blank sheets, e 0.3, 15 faults", f"{e2:.2e}, {e2 / math.exp(-4.5) ** 2:.1f} times the product")
    cur, car = (.95 * m.p_zero(e, 15.0) + .05 * m.p_zero(e, 0.5) for e in (.05, .60))
    r.kv("cursory reader, one document in twenty with 0.5 fault", .1 * cur / (.1 * cur + .9 * car), ".3f")
    for lo, hi in ((28, 60), (32, 52)):
        r.kv(f"example 3, {lo} to {hi} read as 10 and 90 %", 1 - phi(math.log(1.2) / (math.log(hi / lo) / 2 / 1.28155)), ".3f")
    rng, est = random.Random(4119), []
    for _ in range(40000):
        n1, n2, k = m.capture_trial(40, 0.6, 0.5, 0.0, rng)
        est.append((m.chapman(n1, n2, k), m.chapman(n1, n2, k) - (n1 + n2 - k)))
    for j, name in enumerate(("total", "left")):
        s = sorted(q[j] for q in est)
        mu = sum(s) / len(s)
        sd = math.sqrt(sum((q - mu) ** 2 for q in s) / len(s))
        r.kv(f"40 faults (.6, .5), {name}", f"mean {mu:.1f}, sd {sd:.1f}, 95 %: {s[1000]:.1f} to {s[-1000]:.1f}")
    r.line()
    r.line("copies k, any stale, pairs")
    for k in (1, 2, 4, 5, 8):
        r.line(f"{k:3d} {m.p_any_stale(k, .02):.4f} {m.pairs(k)}")
    r.line()
    s = c.reg("small_loop")
    n = len(s["systems_en"])
    k, hits = min_cut(n, s["edges"])
    nm = s["systems_en"]
    r.line(f"small table: blocks {[[nm[i] for i in g] for g in m.scc(n, [tuple(x) for x in s['edges']]) if len(g) > 1]}")
    r.line(f"smallest cut {k}, number of such cuts {len(hits)}")
    for h in hits:
        r.line("   " + "; ".join(nm[a] + ">" + nm[b] for a, b in h))
    b = c.reg("interfaces")
    k, hits = min_cut(len(b["systems_en"]), b["edges"])
    r.line(f"ten systems: smallest cut {k}, number of such cuts {len(hits)}")
    for h in hits:
        r.line("   " + "; ".join(b["systems_en"][x] + ">" + b["systems_en"][y] for x, y in h))
    r.line()
    t = c.reg("two_readers")
    r.kv("beads", t["beads_marked"] * t["beads_second"] / t["beads_both"], ".0f")
    N = m.lincoln_petersen(t["first"], t["second"], t["both"])
    seen = t["first"] + t["second"] - t["both"]
    r.kv("faults, seen, left", f"{N:.0f}, {seen}, {N - seen:.0f}")
    r.kv("Chapman", m.chapman(t["first"], t["second"], t["both"]), ".1f")
    for both in (8, 12, 16, 0):
        L = m.lincoln_petersen(24, 20, both) if both else float("inf")
        r.line(f"both {both:3d}: N {L:.1f}, seen {44 - both}, left {L - 44 + both:.1f}, Chapman {m.chapman(24, 20, both):.1f}")
    r.line()
    # two groups of faults: 50 easy (seen with .9), 50 hard (.1); the reader's variants .7, .3
    for a, b in ((0.9, 0.1), (0.7, 0.3)):
        n1, both = 50 * a + 50 * b, 50 * a * a + 50 * b * b
        r.line(f"easy {a}, hard {b}: each {n1:.0f}, both {both:.1f}, N {n1 * n1 / both:.1f}, seen {2 * n1 - both:.1f}")
    # the crane (example 5): p, early, late, days a month, months, reliability of the answer, days of the larger crane
    p, ke, kl, w, T, q, big = 0.5, 5.0, 60.0, 6.0, 3.0, 0.8, 22.0
    r.kv("crane: decide now", p * kl, ".1f")
    r.kv("crane: wait, full answer", w * T + p * ke, ".1f")
    r.kv("crane: wait, answer right in 0.8", w * T + p * q * ke + p * (1 - q) * kl, ".1f")
    r.kv("crane: last month, 0.8", q * p * (kl - ke) / w, ".2f")
    r.kv("crane: reliability at which waiting = larger", (w * T + p * kl - big) / (p * (kl - ke)), ".3f")
    r.kv("example 3: median of the range, chance over 48", f"{math.sqrt(28 * 60):.1f}, "
         + format(0.5 * math.erfc(math.log(48 / math.sqrt(28 * 60)) / (math.log(60 / 28) / 3.29) / math.sqrt(2)), ".3f"))
    r.save("companion/ch41/expected/l_small.txt")


if __name__ == "__main__":
    main()
