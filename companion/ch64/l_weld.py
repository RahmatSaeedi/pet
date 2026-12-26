r"""Chapter 64, lessons d-pod, d-flaw and d-second: detection against size, what is left, a second look."""
import random
from math import exp, inf, log, sqrt

import common as c
import model as m
from common import Report

P, P2, D = c.POD, c.POD2, c.DIR
A50, S, SX, AC = P["a50_mm"], P["s_ln"], P["size_s_ln"], P["a_crit_mm"]
CLASSES = [(0, 1), (1, 2), (2, 3), (3, 4), (4, inf)]


def classes(n=10000):
    out = []
    F = lambda a: 0. if a == 0 else 1. if a == inf else m.Phi(log(a) / SX)
    for lo, hi in CLASSES:
        cnt = n * (F(hi) - F(lo))
        left = n * m.simpson(lambda x: m.normal_pdf(x, 0, SX) * (1 - m.pod_lognormal(exp(x), A50, S)),
                             log(lo) if lo else -9 * SX, log(hi) if hi < inf else 9 * SX, 2000)
        out.append((lo, hi, cnt, left, 1 - left / cnt))
    return out


def second(rho, a50_2=P2["a50_2_mm"], s=S, a50=A50, s2=P2["s_ln_2"], sx=SX, ac=AC):
    return [1e4 * x for x in m.large_left(rho, s, a50, a50_2, s2, sx, ac)]


RHO = P2["s_hidden"] ** 2 / S ** 2


def both_miss(a, rho, n=4000):
    """The same method twice on one flaw of size a."""
    sh, se = S * sqrt(rho), S * sqrt(1 - rho)
    return m.simpson(lambda h: m.normal_pdf(h, 0, sh) * (1 - m.Phi((log(a / A50) + h) / se)) ** 2, -9 * sh, 9 * sh, n)


def main():
    r = Report()
    r.line("LESSON d-pod: chance of finding a flaw of size a")
    r.table(["size, mm", "found"], [[a, m.pod_lognormal(a, A50, S)] for a in (1, 1.5, 2, 2.5, 3, 4, 5)], [".1f", ".3f"])
    r.kv("sizes found with 0.5, 0.9, 0.99", ", ".join(f"{m.a_at_pod(A50, S, p):.2f}" for p in (.5, .9, .99)))
    r.kv("threshold 1.25 times higher, slope 1: size found with 0.5", A50 * 1.25, ".2f")
    d, lo = D["sound_mm"], D["a50_low_mm"]
    r.kv("false alarms: threshold of method one, and lowered to 1 mm", f"{m.pod_lognormal(d, A50, S):.1e} (z {log(d / A50) / S:.2f}), {m.pod_lognormal(d, lo, S):.4f} (z {log(d / lo) / S:.2f})")
    r.kv("  29 of 29 found by this method at 3 mm", m.pod_lognormal(3., A50, S) ** 29, ".3f")
    r.kv("29 of 29 flaws found: at most missed", m.zero_fail_bound(29, .95), ".3f")
    r.line()
    r.line("LESSON d-flaw: ten thousand flaws, median 1 mm")
    r.table(["from", "to", "flaws", "left", "mean chance"], [list(x) for x in classes()], [".0f", ".0f", ".1f", ".2f", ".3f"])
    r.kv("all left: sum, closed form", f"{sum(x[3] for x in classes()):.1f}, {1e4 * m.survivors_closed(0, SX, A50, S):.1f}")
    a, b = m.Phi(log(3) / SX), m.Phi(log(2) / SX)
    r.kv("by hand, 2 to 3 mm: share, found at 2.4 mm", f"{a:.3f} - {b:.3f} = {a - b:.3f}, {m.pod_lognormal(2.4, A50, S):.3f}")
    rows = []
    for sx in (.4, .5, .6, .7, .8):
        big = 1e4 * m.size_tail(0, sx, AC)
        rows.append([sx, big, m.large_left(0, S, A50, 2.5, .4, sx, AC)[0] * 1e4, 1e2 * m.survivors_closed(0, sx, A50, S)])
    r.table(["spread of ln size", "above 4 mm", "of these left", "all left, %"], rows, [".1f", ".1f", ".2f", ".1f"])
    r.line()
    r.line("LESSON d-second: by hand, 1000 flaws of one size, one in ten badly directed")
    q, g, b = D["share_bad"], D["see_good"], D["see_bad"]
    r.kv("good, bad direction left after one look", f"{1000 * (1 - q) * (1 - g):.0f}, {1000 * q * (1 - b):.0f}")
    r.kv("after the same look twice", f"{1000 * (1 - q) * (1 - g) ** 2:.2f}, {1000 * q * (1 - b) ** 2:.1f}")
    one = (1 - q) * (1 - g) + q * (1 - b)
    r.kv("other method, its own bad directions", 1000 * one ** 2, ".1f")

    def both(q, g, b, f):
        """Both methods miss; the share f of the badly directed flaws of the first is bad for the second."""
        return q * f * (1 - b) ** 2 + 2 * q * (1 - f) * (1 - b) * (1 - g) + (1 - 2 * q + q * f) * (1 - g) ** 2
    r.line("  share of them that is badly directed for the other method too: left")
    r.line("  " + ", ".join(f"{f:.2f}: {1000 * both(q, g, b, f):.1f}" for f in (.10, .25, .50, 1.0)))
    r.line("  three kinds of flaw, 3 mm, share 0.51 of the variance belongs to the flaw: 1/4 weak, 1/2, 1/4 strong")
    sh, se = S * sqrt(RHO), S * sqrt(1 - RHO)
    t = [1 - m.Phi((log(3 / A50) + u * sh) / se) for u in (-1, 0, 1)]
    p1 = 100 * (t[0] / 4 + t[1] / 2 + t[2] / 4)
    r.kv("  misses; left of 100 after one, if independent, after two", ", ".join(f"{x:.3f}" for x in t) + f"; {p1:.1f}, {p1 ** 2 / 100:.2f}, {100 * (t[0] ** 2 / 4 + t[1] ** 2 / 2 + t[2] ** 2 / 4):.2f}")
    r.line()
    r.line("flaws above 4 mm left of 10000 flaws, against the share of the scatter that belongs to the flaw")
    rows = []
    for rho in D["rho_scan"]:
        rho = RHO if rho == .51 else rho
        o, i, rep, oth = second(rho)
        rows.append([rho, o, i, rep, oth, rep / i, rep / oth])
    r.table(["share", "one look", "independent", "same again", "other method", "same/indep", "same/other"], rows, [".2f", ".3f", ".4f", ".3f", ".3f", ".1f", ".2f"])
    r.line("the same flaws, two methods with a common part of what belongs to the flaw (share of the variance 0.51 in both)")
    com = lambda f, rho=RHO, a2=P2["a50_2_mm"], s=S, a50=A50, s2=P2["s_ln_2"], sx=SX, ac=AC: 1e4 * m.two_methods_common(f, rho, s, a50, a2, s2, sx, ac)
    base = second(RHO)[2]
    r.table(["common part", "other method", "same again"], [[f, com(f), base] for f in D["common_scan"]], [".2f", ".3f", ".3f"])
    lo, hi = 0., 1.
    for _ in range(30):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if com(mid) < base else (lo, mid)
    r.kv("equal at common part", hi, ".2f")
    f = lambda rho: second(rho)[2] - second(rho)[3]
    lo, hi = .01, .9
    for _ in range(25):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if f(mid) > 0 else (mid, hi)
    r.kv("same method and other method equal at share", hi, ".2f")
    g2 = lambda a: second(RHO, a50_2=a)[2] - second(RHO, a50_2=a)[3]
    lo, hi = 2.5, 4.
    for _ in range(25):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if g2(mid) > 0 else (lo, mid)
    r.kv("equal at half-size of the other method, mm", hi, ".2f")
    rnd = random.Random(D["vary_seed"])
    for fr in (.10, .25, .50):
        k = 0
        for _ in range(D["vary_n"]):
            u = lambda x: x * (1 + rnd.uniform(-fr, fr))
            v = second(min(.99, u(RHO)), u(P2["a50_2_mm"]), u(S), u(A50), u(P2["s_ln_2"]), u(SX), u(AC))
            k += v[3] < v[2]
        r.kv(f"other method leaves fewer, all inputs by {fr:.0%}", k / D["vary_n"], ".2f")
    rnd = random.Random(D["vary_seed"] + 1)
    for fr in (.10, .25, .50):
        k = 0
        for _ in range(D["vary_n"]):
            u = lambda x: x * (1 + rnd.uniform(-fr, fr))
            q, a2, s_, a5, s2, sx, ac = min(.99, u(RHO)), u(P2["a50_2_mm"]), u(S), u(A50), u(P2["s_ln_2"]), u(SX), u(AC)
            k += com(rnd.random(), q, a2, s_, a5, s2, sx, ac) < second(q, a2, s_, a5, s2, sx, ac)[2]
        r.kv(f"  and the common part anywhere from 0 to 1, {fr:.0%}", k / D["vary_n"], ".2f")
    allrep = m.escape_repeat_shared(0, SX, A50, S * sqrt(1 - RHO), S * sqrt(RHO))
    alloth = m.escape_two_methods(0, SX, A50, S, P2["a50_2_mm"], P2["s_ln_2"])
    r.kv("all sizes, left: same again, other method", f"{allrep:.4f}, {alloth:.4f}")
    c.publish(rep_all=allrep, oth_all=alloth, miss3_same=both_miss(3., RHO))
    r.save(c.out("l_weld"))


if __name__ == "__main__":
    main()
