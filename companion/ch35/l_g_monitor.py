"""Lesson sec-ch35-g-monitor: reading noise, decision level, detection limit
and the bias of 'below L_C counts as zero'. Writes
diagrams/data/ch35-detect.csv. Output: expected/l_g_monitor.txt"""
import math
import common as c
from common import Report, m, data
from homayoun.report import write_csv


# [start: solve]
def levels(sigma0):
    """Net reading = dosimeter - control; both have noise sigma0."""
    s_net = sigma0 * math.sqrt(2.0)
    return s_net, m.critical_level(s_net), m.detection_limit(s_net)
# [end: solve]


def main():
    par = data.reg("ch35.monitoring")
    s0 = par["badge_reading_sigma_mSv"]
    s_net, lc, ld = levels(s0)
    r = Report()
    r.kv("sigma of one reading (mSv)", s0, ".4f")
    r.kv("sigma of net reading (mSv)", s_net, ".4f")
    r.kv("decision level L_C (mSv)", lc, ".4f")
    r.kv("detection limit L_D (mSv)", ld, ".4f")
    r.line()
    r.line("monthly true dose -> chance a month is recorded -> annual recorded")
    r.line("(recorded = reading if above L_C, else 0; mean over reading noise)")
    rows = []
    for d in (0.02, 0.05, 0.10, 0.20, 0.50):
        p = m.detect_probability(d, s_net)
        z = (lc - d) / s_net
        phi = math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
        rec = d * p + s_net * phi        # E[X ; X > L_C] per month, X ~ N(d, s_net)
        rows.append([d, p, 12 * d, 12 * rec])
    r.table(["true/month", "P(recorded)", "true/a", "mean recorded/a"], rows,
            [".2f", ".4f", ".3f", ".3f"])
    r.line()
    r.kv("badges per year", par["badges_per_year"], ".0f")
    r.kv("annual sigma if all 12 summed (mSv)",
         s_net * math.sqrt(par["badges_per_year"]), ".4f")
    r.kv("L_D annual, one yearly badge (mSv)", ld, ".4f")
    r.line()
    r.line("the normal distribution function")
    r.table(["z", "Phi(z)"], [[z, m.norm_cdf(z)] for z in (-1.645, -0.124, 0.0, 0.5, 0.769, 0.936, 1.645)], [".3f", ".4f"])
    r.kv("z for a true month of 0.02", (lc - 0.02) / s_net, ".3f")
    pts = [[i * 0.005, m.detect_probability(i * 0.005, s_net)] for i in range(0, 41)]
    write_csv("diagrams/data/ch35-detect.csv", ["true_mSv", "p_recorded"], pts)
    r.save("companion/ch35/expected/l_g_monitor.txt")


if __name__ == "__main__":
    main()
