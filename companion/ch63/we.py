r"""Worked examples 63-1 (N), 63-2 (G), 63-3 (M) and 63-4 (A).  Every number of the text is printed here."""
import math

import common as c
import l_config as cf
import l_graph as lg
import model as m
from homayoun.report import Report


def we1():
    r = Report()
    P, d = m.spread_exact(lg.NODES, lg.EDGES, lg.PA, "SHD")
    PW, _ = m.spread_exact(lg.NODES, lg.EDGES, lg.PA, "WALL")
    r.line("WE 63-1: the shield calculation changes; 0.3 per arrow")
    r.kv("documents within reach", len(m.reach_set(m.adjacency(lg.NODES, lg.EDGES), lg.NODES.index("SHD"))), ".0f")
    for n in ("WALL", "DOOR", "TEST", "AB"):
        r.kv(f"{n}: chance; 0.3 times that of WALL", f"{P[n]:.4f}, {0.3 * PW[n]:.4f}")
    paths = m.simple_paths(lg.NODES, lg.EDGES, "SHD", "AB")
    r.kv("AB: sum over the paths", f"{len(paths)}: {sum(0.3 ** (len(x) - 1) for x in paths):.4f}")
    r.kv("mean number touched", sum(k * x for k, x in enumerate(d)), ".3f")
    r.kv("the wall not touched", 1 - P["WALL"], ".2f")
    r.save(c.out("we1"))


def we2():
    r = Report()
    new = dict(zip(cf.ITEMS, cf.NREV))
    r.line("WE 63-2: nine documents and the next set that fits")
    # documents whose newest edition fits the wall drawing 3 and everything it was made from
    ok = ["WALL"]
    up = ["SHD", "SRC"]
    keep = {k: new[k] for k in up + ok}
    for it in ("STRM", "FND", "DOOR", "DUCT", "BIMG", "TEST"):
        need = cf.FITS[it][new[it]]
        good = all(dep in keep and keep[dep] in v for dep, v in need.items())
        if good:
            keep[it] = new[it]
        r.line(f"  {it}{new[it]}: " + ("stays" if good else "new edition, or a signature that it still fits"))
    r.kv("stay, to be looked at", f"{len(keep)}, {len(new) - len(keep)}")
    r.save(c.out("we2"))


def we3():
    r = Report()
    C, th, p = c.CLS, m.closing_factor(c.CLO["p_find"], c.CLO["q_fix"]), c.CLO["p_find"]
    left = C["we_hits"] - C["we_same_cause"]
    real = left - C["we_false"]
    r.line("WE 63-3: a list of 90 clashes and the rounds after it")
    r.kv("after one correction", f"{left}: {100 * (1 - left / C['we_hits']):.0f} per cent fewer")
    r.kv("real ones left", real, ".0f")
    r.kv("share false before, after", f"{C['we_false'] / C['we_hits']:.2f}, {C['we_false'] / left:.2f}")
    r.kv("separate causes before, after", f"{1 + real}, {real}")
    r.line("open after round k: " + ", ".join(f"{real * th ** k:.1f}" for k in range(7)))
    r.kv("rounds until at most one", math.ceil(math.log(real) / -math.log(th)), ".0f")
    r.kv("found in all", real / (1 - c.CLO["q_fix"]), ".1f")
    r.save(c.out("we3"))


def we4():
    r = Report()
    ts, off = [2.0, 2.0, 3.0, 1.0, 4.0], 3.0
    W, s = sum(ts), m.sigma_uniform_sum(ts)
    r.line("WE 63-4: five contributions and a common offset of 3 mm")
    r.kv("sum, sum of squares", f"{W:.0f}, {sum(t * t for t in ts):.0f}")
    r.kv("standard deviation, three of them", f"{s:.2f}, {3 * s:.1f}")
    r.kv("with the offset", f"{W + off:.0f}, {3 * s + off:.1f}")
    r.kv("without the largest: three sd", 3 * m.sigma_uniform_sum([2.0, 2.0, 3.0, 1.0]), ".1f")
    g = 10.0
    r.kv("touch at a gap of 10 mm: centred, offset", f"{1 - m.sum_uniform_cdf(g, ts):.5f}, {1 - m.sum_uniform_cdf(g - off, ts):.4f}")
    r.kv("  how many times", (1 - m.sum_uniform_cdf(g - off, ts)) / (1 - m.sum_uniform_cdf(g, ts)), ".0f")
    n0, n1 = 1 - m.norm_cdf(g / s), 1 - m.norm_cdf((g - off) / s)
    r.kv("  the same with the normal curve", f"{n0:.4f}, {n1:.3f}, {n1 / n0:.0f} times")
    r.save(c.out("we4"))


if __name__ == "__main__":
    we1()
    we2()
    we3()
    we4()
