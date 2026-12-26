"""Plot data of the Chapter 62 figures (diagrams/data/ch62-*.csv)."""
import math

import common as c
import l_puzzle as pz
import model as m
from homayoun.report import write_csv


def csv(name):
    return f"diagrams/data/ch62-{name}.csv"


def main():
    write_csv(csv("npow"), ["n", "p90", "p95", "p99"], [[n, .9 ** n, .95 ** n, .99 ** n] for n in range(1, 31)])
    E = c.ITEMS[4]
    write_csv(csv("date"), ["T", "worst", "all"], [[T, m.lognorm_cdf(T, E[1], E[2]), m.p_all_independent(c.ITEMS, T)] for T in range(180, 361, 4)])
    q, D, T0 = c.CC["q_shock"], c.CC["shock_days"], c.DL["due_days"]
    a, b = m.late_count_pmf_common(c.ITEMS, T0, q, D), m.late_count_pmf_indep(c.ITEMS, T0, q, D)
    write_csv(csv("late"), ["k", "ratio"], [[k, a[k] / b[k]] for k in range(5)])
    CT = c.CT
    write_csv(csv("contract"), ["u", "E", "E0"], [[u / 50, m.owner_cost(u / 50, 100, CT["sigma"], CT["k_effort"], CT["rho_risk"]),
                                                  m.owner_cost(u / 50, 100, CT["sigma"], CT["k_effort"], 0.0)] for u in range(51)])
    BD = c.BD
    S = [m.score_price_ratio(BD["price"]), BD["technical"], m.score_min_better(BD["delivery_days"]), BD["record"]]
    write_csv(csv("bids"), ["w", "P", "Q", "R", "S"], [[w / 100] + m.weighted(S, m.reweight(BD["weights"], 0, w / 100)) for w in range(0, 101, 2)])
    write_csv(csv("tco"), ["r", "P", "Q", "R", "S"], [[r / 2] + [c.life_cost(i, r / 200) for i in range(4)] for r in range(0, 31)])
    write_csv(csv("oc"), ["p", "a", "b", "ideal"], [[p / 2, m.accept_prob(13, 0, p / 200), m.accept_prob(65, 3, p / 200), 0] for p in range(0, 41)])
    write_csv(csv("groups"), ["G", "M"], [[G, m.group_interfaces(24, G)] for G in (1, 2, 3, 4, 6, 8, 12, 24)])
    mu = 1.08
    write_csv(csv("spares"), ["S", "empty"], [[s, 1 - (m.pois_cdf(s - 1, mu) if s else 0.0)] for s in range(7)])
    MB = c.MB
    write_csv(csv("cluster"), ["n", "c0", "c5", "c20"], [[n, .95 ** n] + [m.betabinom_cdf(0, n, *m.beta_params(.05, i)) for i in (.05, .2)] for n in range(1, 91, 2)])
    # crossings of the score lines with the price weight (every pair, not only the first two)
    cols = list(zip(*S))
    for i in range(4):
        for j in range(i):
            print(BD["names"][j], BD["names"][i], m.crossing_weight(cols[i], cols[j], BD["weights"], 0))
    print({k: round(v, 4) for k, v in pz.world(**pz.BASE, harbour=True).items()})


if __name__ == "__main__":
    main()
