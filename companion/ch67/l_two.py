r"""Lessons d-conflict, d-priority, d-change: two requirements at once, a rule that goes round, a form for changes."""
import itertools
import math

import numpy as np

import common as c
import model as m

I = c.IF


def cycle_share(n, crit, rng, N=20000):
    bad = 0
    for _ in range(N):
        W = m.majority_wins([list(rng.permutation(n)) for _ in range(crit)])
        sc = sorted((sum(a == x for a, _b in W) for x in range(n)), reverse=True)
        bad += sc != list(range(n - 1, -1, -1))
    return bad / N


def exact_cycle_3():
    P = list(itertools.permutations(range(3)))
    bad = 0
    for t in itertools.product(P, repeat=3):
        W = m.majority_wins(t)
        bad += sorted(sum(a == x for a, _b in W) for x in range(3)) == [1, 1, 1]
    return bad, len(P) ** 3


if __name__ == "__main__":
    r = c.Rep()
    E0 = I["n_S"] * I["n_P"] * I["q0"]
    s = len(I["stages"])
    r.line(f"{I['n_S']} safety and {I['n_P']} protection requirements: {I['n_S'] + I['n_P']} rows, {I['n_S'] * I['n_P']} pairs, q {I['q0']}: {E0:g} conflicts")
    r.line("left after four reviews, each finds half of what it can see; v = share a separate review sees")
    r.table(["v", "left", "against joint"], [[v, m.remaining_after(E0, I["r_joint"] * v, s),
            m.remaining_after(E0, I["r_joint"] * v, s) / m.remaining_after(E0, I["r_joint"], s)] for v in (0.0, 0.1, 0.2, 0.5, 1.0)],
            [".1f", ".2f", ".1f"])
    r.kv("separate reviews worth one joint, v 0.2", math.log(1 - .5) / math.log(1 - .1), ".2f")
    rng = np.random.default_rng(c.MC["seed"])
    # two separate rounds against one joint round: (1-rv)^2 - (1-r) = r(1-2v) + (rv)^2, never negative for v <= 1/2
    g = [(x / 50, y / 100) for x in range(51) for y in range(51)]
    assert all(abs((1 - x * y) ** 2 - (1 - x) - (x * (1 - 2 * y) + (x * y) ** 2)) < 1e-12 for x, y in g)
    r.kv("two separate rounds minus one joint round, least over r 0-1, v 0-0.5", min((1 - x * y) ** 2 - (1 - x) for x, y in g), ".3f")
    r.kv("eight separate rounds, v 0.2, left", m.remaining_after(E0, I["r_joint"] * .2, 2 * s), ".2f")
    r.save(c.out("l_conflict"))

    r = c.Rep()
    P = c.PR
    W = [tuple(x) for x in P["wins"]]
    r.line("cycle in the draft: " + str(m.find_cycle(P["classes"], W)) + "; wins " + str(m.score_order(P["classes"], W)))
    W2 = [x for x in W if x != ("F", "D")] + [("D", "F")]
    r.line("after turning F > D: " + str(m.find_cycle(P["classes"], W2)) + "; wins " + str(m.score_order(P["classes"], W2)))
    orders = [[0, 1, 2], [2, 0, 1], [1, 2, 0]]
    r.line("three orderings, majority: " + str(m.majority_wins(orders)))
    b, t = exact_cycle_3()
    r.kv("three classes, three orderings at random, cycles", f"{b} of {t} = {b / t:.4f}")
    for n in (4, 5, 6, 8, 10):
        r.kv(f"{n} classes, three orderings at random", cycle_share(n, 3, rng), ".3f")
    for n in (3, 4, 6, 10):
        r.kv(f"table by coin, {n} classes, share without a cycle", m.transitive_share(n), ".3g")
    r.save(c.out("l_priority"))

    r = c.Rep()
    H = c.CH
    r.line(f"{H['N_changes']} changes a year, {H['phi']:.0%} touch both groups; the board finds {H['c_board']} of what reaches it unmarked")
    rows = []
    for name, (a, f) in zip("ABC", H["forms"]):
        d = m.form_flow(H["N_changes"], H["phi"], a, f, H["c_board"])
        rows.append([name, a, f, d["flagged"], d["precision"], d["unrouted"]])
    r.table(["form", "a", "f", "marked", "right marks", "missed a year"], rows, ["", ".2f", ".2f", ".1f", ".2f", ".2f"])
    d = m.form_flow(H["N_changes"], H["phi"], *H["forms"][2], H["c_board"])
    tr = H["N_changes"] * H["phi"] * H["forms"][2][0]
    un = tr * (1 - H["K_board"] / d["flagged"])
    r.line(f"form C, board takes {H['K_board']} of {d['flagged']:.1f} without choosing: {un:.2f} of {tr:.1f} relevant files unhandled, with the unmarked {un + d['unrouted']:.2f} a year")
    r.save(c.out("l_change"))
