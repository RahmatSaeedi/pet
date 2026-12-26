"""WE 38-8 (G): decision record for the scope of a first PSA of the teaching
model. The swing of each end-state frequency over a plausible range of one
assumption says where the first analysis effort should go. All ranges are
teaching ranges (tag c); no frequency here is a result about a facility."""
import common as c
import model as m
from homayoun.report import Report


def freqs(beta=c.BETA, ie_scale=1.0, hep_scale=1.0):
    psd = m.exact_mcs(m.mocus(c.SD_TREE, "SD_FAIL"), c.sd_p(beta))
    p = c.dhr_p(beta)
    p["OPER"] = min(1.0, p["OPER"] * hep_scale)
    p["MAKEUP"] = min(1.0, p["MAKEUP"] * hep_scale)
    lh = ut = 0.0
    for ie, house in (("loop_per_a", c.HOUSE_LOOP), ("lof_per_a", c.HOUSE_NOLOOP),
                      ("ria_per_a", c.HOUSE_NOLOOP)):
        f = c.IE[ie] * ie_scale
        q = m.exact_mcs(m.mocus(c.DHR_TREE, "DHR_FAIL", house), p)
        lh += f * (1 - psd) * q
        ut += f * psd
    return lh, ut


# [start: swing]
RANGES = [
    ("common-cause fraction beta", "beta", 0.02, 0.20),
    ("initiating-event frequencies", "ie_scale", 1 / 3, 3.0),
    ("operator error probabilities", "hep_scale", 1 / 5, 5.0),
]
r = Report()
b_lh, b_ut = freqs()
rows = []
for lab, key, lo, hi in RANGES:
    lh_lo, ut_lo = freqs(**{key: lo})
    lh_hi, ut_hi = freqs(**{key: hi})
    rows.append([lab, lh_hi / lh_lo, ut_hi / ut_lo])
rows.sort(key=lambda x: -max(x[1], x[2]))
# [end: swing]
r.line("swing = result at the high end / result at the low end of the range")
r.table(["assumption (range)", "swing LH", "swing UT"], rows, ["s", ".1f", ".1f"])
r.line()
r.line(f"base: f(LH) {b_lh:.3e} /a, f(UT) {b_ut:.3e} /a")
r.line("ranges: beta 0.02 to 0.20; IE x 1/3 to x 3; HEP x 1/5 to x 5")
r.save(c.out("we8"))
