"""WE 35-8 (M): the badge period and what a monitoring programme records.
Output: expected/we8_monitor.txt"""
import math
import common as c
from common import Report, m, data


# [start: solve]
def recorded_annual(true_annual, readings, sigma0):
    """Mean recorded annual dose when the year is cut into `readings` equal
    badge periods; a period below L_C is recorded as zero."""
    s_net = sigma0 * math.sqrt(2.0)
    lc = m.critical_level(s_net)
    d = true_annual / readings
    p = m.detect_probability(d, s_net)
    z = (lc - d) / s_net
    phi = math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
    return readings * (d * p + s_net * phi), p
# [end: solve]


def main():
    par = data.reg("ch35.monitoring")
    s0 = par["badge_reading_sigma_mSv"]
    r = Report()
    for true in (0.3, 0.6, 1.2):
        r.line(f"true annual dose {true:.1f} mSv")
        rows = []
        for n in (12, 4, 2, 1):
            rec, p = recorded_annual(true, n, s0)
            rows.append([n, true / n, p, rec, rec / true])
        r.table(["periods", "dose/period", "P(rec)", "recorded", "recorded/true"], rows,
                ["d", ".3f", ".4f", ".3f", ".3f"])
        r.line()
    s_net = s0 * math.sqrt(2.0)
    for n in (12, 4, 1):
        r.kv(f"dose that is recorded half the time, {n} periods (mSv/a)", n * m.critical_level(s_net), ".3f")
    r.save("companion/ch35/expected/we8_monitor.txt")


if __name__ == "__main__":
    main()
