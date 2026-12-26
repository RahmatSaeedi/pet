"""Lesson sec-ch36-h-surveil: a standby function that fails unseen: mean
unavailability against the test interval. Exact form against the first-order
lam T / 2, and the 1oo2 pair with a common-cause share. Output:
expected/l_h_surveil.txt"""
import common as c
from common import Report, m


# [start: solve]
def table():
    a = c.a36("reliability")
    lam = a["lam_du_per_h"]
    rows = []
    for T in a["test_intervals_h"]:
        ex = m.standby_unavail_exact(lam, T)
        ap = m.standby_unavail_approx(lam, T)
        rows.append((T, lam * T, ex, ap, ap / ex - 1.0,
                     m.one_oo_two_unavail(ex, 0.05)))
    return lam, rows
# [end: solve]


def main():
    lam, rows = table()
    r = Report()
    r.kv("undetected failure rate", lam, ".1e", "1/h")
    r.line()
    r.table(["T (h)", "lam T", "U exact", "U = lam T/2", "approx error",
             "1oo2 beta 0.05"],
            [[T, x, e, a, d, p] for T, x, e, a, d, p in rows],
            [".0f", ".4f", ".4e", ".4e", ".2e", ".3e"])
    r.line()
    r.kv("U(T=8760) / U(T=168)", rows[-1][2] / rows[0][2], ".1f")
    r.kv("T ratio", rows[-1][0] / rows[0][0], ".1f")
    r.save(c.out("l_h_surveil"))


if __name__ == "__main__":
    main()
