r"""Chapter 64, lessons c-evid, e-fin, c-group and e-meas: what a sample of measured pieces says."""
import random
from math import comb

import common as c
import model as m
from common import Report

S, ME, PN = c.SMP, c.MEAS, c.PAN
N = S["N_installed"]


def evid(r):
    r.line("LESSON c-evid: twenty pieces, none bad; pieces without number")
    r.table(["bad share", "20 good in a row"], [[p, (1 - p) ** 20] for p in (.01, .05, .10, .139, .15, .20)], [".3f", ".4f"])
    r.line("  0.9^2, ^4, ^8, ^16: " + ", ".join(f"{.9 ** k:.4f}" for k in (2, 4, 8, 16)))
    r.table(["pieces", "bound"], [[n, m.zero_fail_bound(n, .95)] for n in (20, 29, 59, 100, 299)], ["d", ".4f"])
    r.table(["statement: share below", "good pieces needed"], [[p, m.n_for_bound(p, .95)] for p in (.10, .05, .01)], [".2f", "d"])
    r.kv("a lot with 2 % bad: 59 good in a row", .98 ** 59, ".3f")
    r.line()


def fin(r):
    r.line("LESSON e-fin: 120 pieces, drawn without putting back")
    r.table(["bad M", "20 of 120 good", "with putting back"], [[M, m.hyper_p_none(N, M, 20), (1 - M / N) ** 20] for M in (6, 10, 12, 15, 16, 17)], ["d", ".4f", ".4f"])
    r.kv("largest M if each piece were put back", next(M for M in range(1, 99) if (1 - (M + 1) / N) ** 20 < .05), "d")
    r.table(["measured, all good", "at most bad"], [[n, m.at_most(N, n, 0)] for n in (10, 20, 30, 40, 60, 80, 100, 114, 120)], ["d", "d"])
    r.line("40 measured, 1 bad and put right")
    for M in (10, 11, 12):
        t = [comb(M, i) * comb(N - M, 40 - i) / comb(N, 40) for i in (0, 1)]
        r.line(f"  M = {M}: {t[0]:.4f} + {t[1]:.4f} = {sum(t):.4f}")
    r.kv("at most left", m.at_most_left(N, 40, 1), "d")
    r.line("ten pieces, four measured: the bounds are fixed before the start")
    U = [m.at_most(10, 4, k) for k in range(5)]
    r.line("  bounds for 0, 1, 2, 3, 4 found: " + ", ".join(map(str, U)))
    r.line("  chance of a false sentence for M = 0 ... 10: " + ", ".join(
        f"{sum(comb(M, k) * comb(10 - M, 4 - k) for k in range(5) if 4 - k <= 10 - M and U[k] < M) / 210:.3f}" for M in range(11)))
    r.line()


def group(r):
    r.line("LESSON c-group: one of twelve panels of ten pieces is bad throughout")
    a = m.hyper_p_none(N, 10, 20)
    b = comb(11, 2) / comb(12, 2)
    r.kv("twenty pieces at random: no bad piece seen", a, ".4f")
    r.kv("two whole panels at random: no bad piece seen", b, ".4f")
    rnd = random.Random(c.MC["seed"])
    T = c.MC["n_mc_small"]
    lone = sum(all(x >= 10 for x in rnd.sample(range(N), 20)) for _ in range(T)) / T
    spread = 0
    for _ in range(T):
        bad = set(rnd.sample(range(N), 10))
        spread += not bad.intersection(rnd.sample(range(N), 20))
    se = (a * (1 - a) / T) ** .5
    r.kv(f"  drawn {T} times, bad pieces in one panel", f"{lone:.4f} +- {se:.4f}")
    r.kv(f"  drawn {T} times, bad pieces spread", f"{spread / T:.4f} +- {se:.4f}")
    g = m.grids_bound(12, 2)
    r.kv("two whole panels good: chance if 8, 9 panels are bad", f"{m.hyper_p_none(12, 8, 2):.4f}, {m.hyper_p_none(12, 9, 2):.4f}")
    r.kv("  bound: panels, pieces", f"{g}, {10 * g}")
    r.kv("twenty good pieces if 60 of 120 are bad; each bad with 0.5", f"{m.hyper_p_none(N, 60, 20):.1e}, {.5 ** 20:.1e}")
    r.kv("panels to look at (one piece each) for the statement 'no panel wholly bad' at 95 %", next(n for n in range(1, 13) if 1 - n / 12 <= .05), "d")
    q, h = PN["day_bad"], PN["bad_in_bad_day"]
    r.kv("one wall in ten made with a wrong jig; mean share of bad pieces", q * h, ".3f")
    x = q * h ** 20
    r.kv("this wall was one of them, after 20 good pieces", x / (x + 1 - q), ".1e")
    r.kv("the next wall is one of them", q, ".2f")
    r.line()


def meas(r):
    T, sp = ME["T_mm"], ME["sigma_process_mm"]
    r.line(f"LESSON e-meas: tolerance {T} mm, scatter of the work {sp} mm")
    r.kv("truly outside", m.p_out(T, sp), ".4f")
    r.line("reading error 0.6 mm: chance that a piece is accepted")
    P = lambda x, A, s=.6: m.Phi((A - x) / s) - m.Phi((-A - x) / s)
    r.table(["true deviation", "limit 3.0", "limit 2.4"], [[x, P(x, 3.), P(x, 2.4)] for x in (0, 2.4, 2.7, 3.0, 3.3, 3.6, 4.2)], [".1f", ".3f", ".3f"])
    rows = []
    for g in (0., .3, .6, 1.0):
        pa, fa, fr = m.accept_probs(T, sp, .6, T - g)
        rows.append([g, 1000 * pa, 1000 * fa, 1000 * fr, fa / m.p_out(T, sp)])
    r.line("of 1000 pieces")
    r.table(["guard band", "accepted", "accepted, truly out", "rejected, truly in", "share of the bad accepted"], rows, [".1f", ".0f", ".1f", ".1f", ".3f"])
    r.kv("0.3 mm reading error, no guard band: share of the bad accepted", m.accept_probs(T, sp, .3, T)[1] / m.p_out(T, sp), ".3f")
    s = round(1 - rows[0][4], 2)
    r.kv(f"20 of 120 good, bad ones recognised with {s}: at most bad", m.at_most(N, 20, 0, s), "d")
    pa, fa, fr = m.accept_probs(T, sp, .6, T)
    ok, qb = 1 - fr / (1 - m.p_out(T, sp)), fa / m.p_out(T, sp)
    r.kv("  good pieces rejected; twenty accepted when none is bad", f"{1 - ok:.4f}, {ok ** 20:.3f}")
    acc = lambda M: sum(comb(M, i) * comb(N - M, 20 - i) / comb(N, 20) * qb ** i * ok ** (20 - i) for i in range(min(M, 20) + 1))
    r.kv("  both errors counted: at most bad", next(M for M in range(121) if acc(M + 1) < .05), "d")
    f = 1 - s * 20 / N
    r.kv("  by hand: factor, powers 22 and 23", f"{f:.3f}, {f ** 22:.3f}, {f ** 23:.3f}")
    half = lambda M: .5 * m.seen_or_fewer(0, N, M, 20, 1.0) + .5 * m.seen_or_fewer(0, N, M, 20, 2 * s - 1)
    r.kv("  misses that come together (half of the walls 1, half 0.52): 21 bad unseen", half(21), ".3f")
    r.line("both columns smaller: work scatter 1.35; mean of two and of four readings")
    for a, b in ((1.35, .6), (sp, .6 / 2 ** .5), (sp, .3)):
        v = m.accept_probs(T, a, b, T)
        r.kv(f"  work {a}, reading {b:.2f}: accepted out, rejected in", f"{1000 * v[1]:.1f}, {1000 * v[2]:.1f}")


if __name__ == "__main__":
    r = Report()
    for f in (evid, fin, group, meas):
        f(r)
    r.save(c.out("l_sample"))
