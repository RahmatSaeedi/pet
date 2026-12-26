"""Lesson sec-ch35-g-period: wear period, noise and recorded dose.
Output: expected/l_g_period.txt"""
import math
import common as c
from common import Report, m, data


# [start: solve]
def recorded_per_year(true_a, n, sigma0):
    """Mean annual dose recorded with n badges a year when a reading
    below L_C is recorded as zero, and the noise of the plain sum."""
    s_net = sigma0 * math.sqrt(2.0)
    lc = m.critical_level(s_net)
    d = true_a / n
    p = m.detect_probability(d, s_net)
    z = (lc - d) / s_net
    phi = math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
    return n * (d * p + s_net * phi), p, s_net * math.sqrt(n)
# [end: solve]


def main():
    par = data.reg("ch35.monitoring")
    s0 = par["badge_reading_sigma_mSv"]
    r = Report()
    r.kv("sigma of one reading (mSv)", s0, ".3f")
    r.line()
    for true_a in (0.1, 0.3, 1.0):
        r.line(f"true annual dose {true_a} mSv")
        rows = []
        for n in (12, 4, 2, 1):
            rec, p, sg = recorded_per_year(true_a, n, s0)
            rows.append([n, true_a / n, p, rec, rec / true_a, sg])
        r.table(["badges/a", "per badge", "P(rec)", "rec/a", "rec/true",
                 "sum sigma"], rows, [".0f", ".4f", ".4f", ".4f", ".3f", ".4f"])
        r.line()
    inv = par["investigation_fraction_of_constraint"] * \
        data.reg("ch35.constraint_budget")["worker_constraint_mSv_per_a"]
    r.kv("investigation level (mSv/a)", inv, ".2f")
    for n in (12, 4, 1):
        _, _, sg = recorded_per_year(inv, n, s0)
        r.kv(f"sum noise as share of it, {n} badges", sg / inv, ".3f")
    r.save("companion/ch35/expected/l_g_period.txt")


if __name__ == "__main__":
    main()
