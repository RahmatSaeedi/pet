r"""Lessons e-docs, e-baseline and f-merge of Chapter 63.  Raw strings only."""
import math
import random

import common as c
import model as m
from homayoun.report import Report

D, B, MG = c.DOC, c.BAS, c.MRG
R, TAU, CAP, K = D["r_per_week"], D["tau_weeks"], D["T_stop_weeks"], D["holders"]
FITS = {k: {int(a): v for a, v in d.items()} for k, d in B["fits"].items()}
ITEMS, NREV = B["items"], B["n_rev"]


def timeline(k, cap, seed, total=1.0e8, batches=20):
    """Sampled share of time in which at least one of k followers still holds the edition before the last one."""
    rnd = random.Random(seed)
    fr, ne = [], 0
    for _ in range(batches):
        t, cov, end, span = 0.0, 0.0, 0.0, total / batches
        while True:
            t -= math.log(1 - rnd.random()) / R
            if t > span:
                break
            ne += 1
            d = max(-TAU * math.log(1 - rnd.random()) for _ in range(k))
            b = t + (d if cap is None else min(d, cap))
            if b > end:
                cov += b - max(t, end)
                end = b
        fr.append(cov / span)
    mean = sum(fr) / batches
    return mean, math.sqrt(sum((x - mean) ** 2 for x in fr) / (batches - 1) / batches), ne


def docs():
    r = Report()
    r.line("e-docs: how long somebody works with an old copy (A-1246)")
    r.kv("editions per week, mean delay (weeks)", f"{R}, {TAU}")
    r.kv("changes a year", 52 * R, ".1f")
    r.kv("share of time old, one holder", m.p_stale(R, TAU), ".5f")
    r.kv("  delay at most one week", m.p_stale(R, TAU, CAP), ".5f")
    r.kv("  half the delay for everybody", m.p_stale(R, TAU / 2), ".5f")
    rows = [[k, m.mean_max_delay(k, TAU), m.p_any_stale(k, R, TAU), m.p_any_stale_wrong(k, R, TAU), m.p_any_stale(k, R, TAU, CAP)]
            for k in (1, 3, 4, 10, 40)]
    r.table(["holders", "last one (weeks)", "somebody old", "as if independent", "delay at most 1"], rows,
            [".0f", ".2f", ".4f", ".4f", ".4f"])
    s = {}
    for tag, k, cap, seed in (("nc", 1, None, 6320), ("cap", 1, CAP, 6321), ("k4", 4, None, 6322)):
        mean, se, ne = timeline(k, cap, seed)
        s["doc_ts_mean_" + tag], s["doc_ts_se_" + tag] = mean, se
        r.kv(f"sampled, {k} holder(s), cap {cap}", f"{mean:.6f} +- {se:.6f}")
        r.line(f"    seed {seed}, 20 time lines of 5 000 000 weeks, {ne} editions")
    r.line("share of time without the LATEST edition (an earlier one may be on its way)")
    r.kv("  exponential delay", R / (R + 1 / TAU), ".4f")
    r.kv("  always two weeks", 1 - math.exp(-R * TAU), ".4f")
    r.kv("  nine of ten at once, one of ten after 20 weeks", 0.1 * (1 - math.exp(-R * 20)), ".4f")
    r.save(c.out("l_docs"))
    c.publish(doc_p=m.p_stale(R, TAU), doc_pcap=m.p_stale(R, TAU, CAP), doc_any40=m.p_any_stale(K, R, TAU),
              doc_any4=m.p_any_stale(4, R, TAU), doc_any40_wrong=m.p_any_stale_wrong(K, R, TAU), doc_p41_rtau=m.rtau_from_p(c.P41), **s)


def baseline():
    r = Report()
    r.line("e-baseline: which editions belong together (A-1247)")
    small = [i for i in ITEMS if i in B["small"]]
    nr = [NREV[ITEMS.index(i)] for i in small]
    pub = {}
    for tag, items, rev in (("small", small, nr), ("all", ITEMS, NREV)):
        good, tot = m.fitting_sets(items, rev, FITS)
        r.kv(f"{len(items)} documents: sets, sets that fit", f"{tot}, {len(good)}")
        for g in good:
            r.line("   " + " ".join(f"{k}{v}" for k, v in g.items()))
        r.line("  newest of everything does not fit:")
        for a, x, b, y in m.misfits(dict(zip(items, rev)), FITS):
            r.line(f"    {a}{x} with {b}{y}")
        pub[tag] = (len(good), tot)
    r.save(c.out("l_baseline"))
    c.publish(bl_ok=pub["all"][0], bl_tot=pub["all"][1], bl_small_ok=pub["small"][0], bl_small_tot=pub["small"][1])


def merge():
    r = Report()
    N, n = MG["N_files"], MG["n_edit"]
    r.line("f-merge: two people change one model at the same time (A-1248)")
    r.kv("files, changed by each", f"{N}, {n}")
    ex = 1 - m.p_no_overlap(N, n, n)
    r.kv("some file changed by both", ex, ".4f")
    r.kv("  approximation 1 - exp(-n^2/N)", 1 - m.p_no_overlap_exp(N, n, n), ".4f")
    r.table(["changed by each", "both touch a file"], [[k, 1 - m.p_no_overlap(N, k, k)] for k in (3, 6, 12, 20, 40)], [".0f", ".4f"])
    r.save(c.out("l_merge"))
    c.publish(mg_exact=ex, mg_approx=1 - m.p_no_overlap_exp(N, n, n))


if __name__ == "__main__":
    docs()
    baseline()
    merge()
