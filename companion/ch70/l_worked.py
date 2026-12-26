r"""Chapter 70 worked examples (A-1384) and the review lesson (A-1382, A-1383)."""
import math

import common as c
import model as m

E = c.A("examples")
C11 = c.data.half_life("C-11", "min")


def main():
    r = c.Rep()
    v = c.all_values()
    x, w = E["x"], E["window_min"]
    t0, t1 = m.minutes(x, 1, C11), m.minutes(x * (1 + E["more"]), 1, C11)
    full = 1 - 2 ** (-w / C11)
    r.line(f"we1: C-11 {C11:.2f} min; x {x} -> {x * 1.1:.2f}; beam {t0:.2f} -> {t1:.2f} min ({100 * m.rel(t1, t0):+.1f} %); gap {w - t0:.2f} -> {w - t1:.2f} min ({100 * m.rel(w - t1, w - t0):+.0f} %)")
    r.line(f"  elasticity {m.minutes_elasticity(x):.3f}; gap elasticity {-t0 / (w - t0) * m.minutes_elasticity(x):.2f}; x at a full window {full:.4f}, {100 * m.rel(full, x):+.1f} %")
    k = (1 + E["more"]) ** 2
    r.line(f"we2: factor {k:.3f}; extra concrete {E['tvl_cm'] * math.log10(k):.2f} cm; spare {E['spare_cm']} cm covers a factor {10 ** (E['spare_cm'] / E['tvl_cm']):.3f}, both inputs {100 * (10 ** (E['spare_cm'] / E['tvl_cm'] / 2) - 1):.1f} %")
    lim = v["sat4"] * (1 - 2 ** (-20.0 / c.F18)) / v["eob4"]
    r.line(f"we3: beam room {100 * (lim - 1):.2f} %; slots room {100 * (E['slots'] / E['patients'] - 1):.1f} %; dose room {100 * (3 / v['dose5'] - 1):.1f} %; one more patient {100 / E['patients']:.2f} %")
    r.line(f"  beam with 19 of 18: {m.minutes(v['eob4'] * 19 / 18, v['sat4'], c.F18):.2f} min; from 45.5 GBq {m.minutes(45.5 * 19 / 18, v['sat4'], c.F18):.3f} min")
    r.line(f"we4: {E['need_a'] / E['keep_a']:.2f} and {E['need_b'] / E['keep_b']:.2f} GBq; needs {100 * m.rel(E['need_b'], E['need_a']):+.0f} %, kept shares {100 * m.rel(E['keep_b'], E['keep_a']):+.0f} %; 0.44 for both {E['need_a'] / E['keep_b']:.1f} and {E['need_b'] / E['keep_b']:.1f}")
    W, n = c.A("week"), E["sheets"]
    allp = n * (n - 1) // 2
    cap = m.capture(E["first"], E["second"], E["both"])
    r.line(f"we5: pairs {allp}; all {n * W['hours_per_sheet'] + allp * W['hours_per_pair']:g} h; chosen {E['opened'] * W['hours_per_sheet'] + E['linked_pairs'] * W['hours_per_pair']:g} h; capture {cap}")
    rv = c.A("review")
    r.line(f"review: {m.capture(rv['first'], rv['second'], rv['both'])}")
    r.line(f"  checks: 8 sheets {28} pairs {8 * 3 + 28 * .5:g} h; 12, 10, 8: {m.capture(12, 10, 8)}")
    r.save(c.out("l_worked"))


if __name__ == "__main__":
    main()
