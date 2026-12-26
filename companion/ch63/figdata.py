r"""Plot data of the Chapter 63 figures (diagrams/data/ch63-*.csv)."""
import common as c
import l_graph as lg
import model as m
from homayoun.report import write_csv

E, CL, TO = c.ESC, c.CLO, c.TOL
p, q, pb = E["p_check"], E["q_common"], E["p_blind"]


def csv(name):
    return f"diagrams/data/ch63-{name}.csv"


def main():
    rec = m.mean_catch(p, pb, q)
    write_csv(csv("escape"), ["n", "product", "all", "between"],
              [[n, 100 * (1 - rec) ** n, 100 * m.escape_mix(p, pb, q, n), 100 * q * (1 - pb) ** n] for n in range(0, 9)])
    write_csv(csv("next"), ["k", "share"], [[n + 1, 100 * (1 - m.escape_mix(p, pb, q, n + 1) / m.escape_mix(p, pb, q, n))] for n in range(0, 8)])
    a, b, rows = CL["R0"], 0.0, []
    for k in range(9):
        rows.append([k, CL["R0"] * (1 - CL["p_find"]) ** k, m.burndown(CL["R0"], CL["p_find"], CL["q_fix"], k), a + b])
        fa, fb = CL["p_find"] * a, pb * b
        a, b = a - fa, b - fb + CL["q_fix"] * (fa + fb)
    write_csv(csv("rounds"), ["k", "clean", "same", "between"], rows)
    ts, h = TO["contributors_mm"], 0.25
    F = lambda x: m.sum_uniform_cdf(min(max(x, -17.5), 17.5), ts)
    dens = lambda x: (F(x + h / 2) - F(x - h / 2)) / h
    write_csv(csv("tail"), ["x", "centred", "offset"], [[x / 2, dens(x / 2), dens(x / 2 - TO["offset_mm"])] for x in range(-40, 45)])
    d = m.spread_exact(lg.NODES, lg.EDGES, lg.PA, "WALL")[1]
    dm = lg.mixed("WALL")[1]
    write_csv(csv("spread"), ["k", "indep", "common"], [[k, 100 * d[k], 100 * dm[k]] for k in range(10)])
    write_csv(csv("touch"), ["g", "p", "one"], [[g / 2, m.clash_probability(g / 2, 7, 7), 1.0] for g in range(-60, 81)])
    N = c.MRG["N_files"]
    write_csv(csv("merge"), ["n", "p"], [[n, 100 * (1 - m.p_no_overlap(N, n, n))] for n in range(0, 41)])


if __name__ == "__main__":
    main()
