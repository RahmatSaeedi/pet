"""WE 25-9 (G): decision record for the Lu-177 direct-route irradiation time
in the trap. A teaching record, not a project decision.
Output: expected/we9_record.txt
"""
from __future__ import annotations

import common as c
from common import Report, m, data
from l_g_trade import state, t_for_ratio, RATIO_LIMIT
from l_g_opt import species, make_activity


# [start: solve]
def candidates():
    """Four candidate irradiation lengths (d) and the three criteria."""
    tau = float(data.reg("ch25.delivery")["turnaround_d"])
    p, b, a, lam = species()[0][1]
    t_rate, _ = m.optimum_rate(make_activity(p, b, a, lam), tau * c.DAY, 60 * c.DAY)
    t_star = m.t_max(b, a)
    t_lim = t_for_ratio(RATIO_LIMIT)
    rows = []
    for name, T in (("rate optimum", t_rate / c.DAY), ("planned 7 d", 7.0),
                    ("purity limit", t_lim), ("A_EOB maximum", t_star / c.DAY)):
        s = state(T)
        rows.append((name, T, s["A_del"] / 1e12, s["A_del"] / 1e12 / (T + tau),
                     100 * s["burnt"], s["ratio_del"]))
    return rows


def with_sigma(fac):
    """T* (d) and the gain of 3 d over 7 d in activity per day of position,
    with the burn-out cross section of Lu-177 multiplied by fac."""
    from l_c_coupled import lu_pair
    tau = float(data.reg("ch25.delivery")["turnaround_d"]) * c.DAY
    sc, p, b, _ = lu_pair()
    f = make_activity(p, b, sc["lam177"] + fac * sc["burn"], sc["lam177"])
    T, _ = m.optimum_rate(f, tau, 60 * c.DAY)
    per = lambda d: f(d * c.DAY) / (d * c.DAY + tau)
    return T / c.DAY, per(3.0) / per(7.0) - 1.0
# [end: solve]


def main():
    r = Report()
    r.line("Decision record: irradiation length, Lu-177 direct route, trap")
    r.line("Options: four lengths; criteria: A at delivery, A per reactor")
    r.line("day (T + 1 d), Lu-176 consumed, 177m/177 ratio at delivery")
    r.line()
    rows = candidates()
    r.table(["option", "T d", "A_del TBq", "TBq/(T+1)", "used %", "177m/177"],
            [list(x) for x in rows], ["s", ".2f", ".3f", ".3f", ".1f", ".2e"])
    r.line(f"purity limit = longest T with ratio <= {RATIO_LIMIT:.1e} (teaching)")
    r.line()
    r.line("Does the choice change with the least known input, sigma(Lu-177)?")
    out = []
    for fac in (0.5, 1.0, 2.0):
        T, gain = with_sigma(fac)
        out.append([fac, T, 100 * gain])
    r.table(["x 1000 b", "T* d", "3 d over 7 d, %"], out, [".1f", ".2f", "+.0f"])
    r.line("T* moves by a tenth of a day and 3 d stays ahead: a measurement")
    r.line("changes the numbers of the record, not the choice.")
    r.line()
    r.line("Reopen the record if: tau changes, the trap flux changes by more than")
    r.line("10 %, or a target mass change makes self-shielding matter (Ch 26).")
    r.save("companion/ch25/expected/we9_record.txt")


if __name__ == "__main__":
    main()
