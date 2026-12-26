"""Lesson sec-ch41-c-basis: a design basis covers a PARAMETER range, not an event name.
Frequency bins and the delay sweep come from Chapter 37 and 38 (A-802).
Output: expected/l_c_basis.txt"""
import common as c
from common import Report, m, data


def main():
    fb = data.reg("ch37.freq_bins")
    cat = data.reg("ch37.pie_catalogue")
    r = Report()
    r.line("design-basis partition of the Chapter 37 event catalogue")
    r.kv("AOO lower bound", fb["aoo_min_per_a"], ".0e", "1/a")
    r.kv("design-basis lower bound", fb["dba_min_per_a"], ".0e", "1/a")
    # [start: solve]
    count = {"AOO": 0, "DBA": 0, "BDBA": 0}
    for e in cat:
        cls = m.freq_class(e["f"], fb["aoo_min_per_a"], fb["dba_min_per_a"])
        count[cls] += 1
    r.line()
    for k, n in count.items():
        r.kv("events in " + k, n, "d")
    for cut in (1e-5, 1e-6, 1e-7):
        n3 = {"AOO": 0, "DBA": 0, "BDBA": 0}
        for e in cat:
            n3[m.freq_class(e["f"], fb["aoo_min_per_a"], cut)] += 1
        r.line(f"cutoff {cut:.0e}: AOO {n3['AOO']:2d}  DBA {n3['DBA']:2d}"
               f"  BDBA {n3['BDBA']:2d}")
    r.line()
    ut, lh = c.hv(38, "end_state.UT_per_a"), c.hv(38, "end_state.LH_per_a")
    for nm, f in (("end state UT (shutdown fails)", ut),
                  ("end state LH (heat removal lost)", lh)):
        cls = m.freq_class(f, fb['aoo_min_per_a'], fb['dba_min_per_a'])
        r.line(f"{nm:<34}{f:10.3e} 1/a  {cls}")
    r.line()
    d = c.reg("design_basis_demo")["bounding_delay_s"]
    keys = ["ria.fast_1p50.peak_MW_delay_0125e-4s", "ria.fast_1p50.peak_MW",
            "ria.fast_1p50.peak_MW_delay_1000e-4s"]
    pk = [c.hv(37, k) for k in keys]
    r.line("shutdown delay s    peak power MW")
    for t, p in zip(d, pk):
        r.line(f"{t:14.4f}{p:18.2f}")
    s1 = m.loglog_slope(d[0], pk[0], d[1], pk[1])
    s2 = m.loglog_slope(d[1], pk[1], d[2], pk[2])
    r.kv("log-log slope, 12.5 -> 25 ms", s1, ".3f")
    r.kv("log-log slope, 25 -> 100 ms", s2, ".3f")
    held = pk[1] * (d[2] / d[1]) ** s1
    r.kv("peak at 100 ms if the first slope held", held, ".1f", "MW")
    r.kv("that over the published value", held / pk[2], ".2f")
    r.kv("published peak 100 ms over 25 ms", pk[2] / pk[1], ".3f")
    # [end: solve]
    r.line()
    r.kv("three insertion peaks (MW)", ", ".join(f"{c.hv(37, k):.1f}" for k in
         ("ria.fast_1p50.peak_MW", "ria.fast_1p35.peak_MW", "ria.slow_0p09.peak_MW")))
    r.save("companion/ch41/expected/l_c_basis.txt")
    return count, ut, lh, pk, s1, s2


if __name__ == "__main__":
    main()
