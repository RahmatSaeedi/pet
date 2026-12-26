"""WE 41-2: classify thirteen generic campus SSCs with the decision function of the lesson,
read the seismic category and quality class off the safety class, and measure how many
classes move when the thresholds move (A-803). Output: expected/we2_classify.txt"""
import common as c
from common import Report, m
import l_d_class as lc


def main():
    v = c.reg("classification")
    F, D, Fcf, rows = lc.ssc_rows()
    r = Report()
    r.line("classification of generic campus SSCs (teaching decision function)")
    # [start: solve]
    r.line("id   class  seismic  quality   E (Gy/a)")
    for i, _, fn, f, d, sh, e, cl, dec in rows:
        r.line(f"{i:<5}{cl:<7}{v['seismic_by_class'][cl]:<9}"
               f"{v['quality_by_class'][cl]:<10}{e:9.2e}")
    base = [x[7] for x in rows]
    r.line()
    r.line("classes that change when every threshold is multiplied by:")
    for fac in (0.1, 0.3, 3.0, 10.0):
        th = [t * fac for t in v["thresholds_gy_per_a"]]
        new = [m.classify(x[6], th) for x in rows]
        ch = sum(1 for a, b in zip(base, new) if a != b)
        r.line(f"  x{fac:<5g} -> {ch} of {len(rows)} SSCs change")
    # [end: solve]
    ncf = 0.038 * D["CF"]
    r.line()
    r.kv("s8 with the catalogue frequency 0.0380 (E)", ncf, ".2e")
    r.kv("s8 class with that frequency", m.classify(ncf, v["thresholds_gy_per_a"]))
    r.save("companion/ch41/expected/we2_classify.txt")
    return rows


if __name__ == "__main__":
    main()
