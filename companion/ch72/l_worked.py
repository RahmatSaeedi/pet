r"""Chapter 72: the four worked examples."""
import math

import common as c
import model as m
from homayoun.chapters import load
from homayoun import data

GA68 = data.half_life("Ga-68", "min")


def crews(k):
    """Length (d) of Chapter 65's twelve-system network with k crews, by the rule of that chapter."""
    m65, c65 = load(65, "model"), load(65, "common")
    t = c65.system_tasks()
    crew = {x[0] for x in t if x[0].startswith("test_") or x[0] == "itest"}
    return m65.list_schedule(t, k, crew_names=crew)[0]


def one_crew_bound():
    """Chapter 65's lower bound for one crew: days before the first test, all test days in a row, days after the last."""
    m65, c65 = load(65, "model"), load(65, "common")
    t = c65.system_tasks()
    crew = {x[0] for x in t if x[0].startswith("test_") or x[0] == "itest"}
    res, cp, _ = m65.cpm(t)
    head, tail = min(res[n]["ES"] for n in crew), min(cp - res[n]["EF"] for n in crew)
    return max(cp, head + sum(x[1] for x in t if x[0] in crew) + tail)


def limit(one, two):
    """Highest c/l at which a second crew pays: days saved over extra crew days."""
    return (one - two) / (2 * two - one)


def main():
    r = c.Rep()
    base, cont, p, req = 240, 36, 0.75, (5, 9, 4)
    z = m.Phiinv(p)
    sd = cont / z
    r.line(f"we1: z({p}) = {z:.4f}; sd {sd:.2f}")
    left = cont
    for g in req:
        left -= g
        r.line(f"  request {g}: left {left}, z {left / sd:.3f}, confidence {m.conf(left, sd):.4f}")
    lim = cont - m.Phiinv(0.6) * sd
    r.line(f"  z(0.6) {m.Phiinv(.6):.4f}; growth that leaves 0.6: {lim:.2f}; room after the three {lim - sum(req):.2f}")
    s = [6, 3, 5, 2]
    r.line(f"we2: sds {s}: {m.quad(s):.3f}, squares {[x * x for x in s]} sum {sum(x * x for x in s)}")
    for i in range(4):
        t = list(s)
        t[i] /= 2
        r.line(f"  halve {i + 1}: {m.quad(t):.3f}")
    t = [3, 3, 5, 2]
    for i in range(4):
        u = list(t)
        u[i] /= 2
        r.line(f"  then {i + 1}: {m.quad(u):.3f}")
    r.line(f"  first one twice: {m.quad([1.5, 3, 5, 2]):.3f}; best pair {min((m.quad([x / (2 if k in (i, j) else 1) for k, x in enumerate(s)]), i + 1, j + 1) for i in range(4) for j in range(i))}")
    L = [crews(k) for k in (1, 2, 3)]
    r.line(f"we3: {L}; saved {L[0] - L[1]}; crew days {L[0]}, {2 * L[1]}; extra {2 * L[1] - L[0]}; break-even {(L[0] - L[1]) / (2 * L[1] - L[0]):.4f}; third crew saves {L[1] - L[2]}; at 0.2: {L[0] - L[1] - 0.2 * (2 * L[1] - L[0]):.2f}")
    lb = one_crew_bound()
    r.line(f"  lower bound of Chapter 65 for one crew {lb:.0f} d: saved {lb - L[1]:.0f}, extra {2 * L[1] - lb:.0f} crew days, break-even {limit(lb, L[1]):.4f}; at 0.2: {lb - L[1] - 0.2 * (2 * L[1] - lb):.2f}")
    n, a, dt, tot = 6, 150, 20, 900
    r.line(f"we4: Ga-68 {GA68} min, q {2 ** (dt / GA68):.4f}: " + " ".join(f"{m.total(k, dt, GA68):.3f}" for k in range(1, n + 1)) + f"; full {m.walk(tot, [a] * n, dt, GA68)}; needed {a * m.total(n, dt, GA68):.0f} = {m.total(n, dt, GA68) / n:.3f}")
    r.line(f"  posterior from 0.3 with three alike 0.3; one asks (0.5): {m.posterior(.3, .5):.4f}; three independent {m.posterior(.3, .125):.4f}")
    r.save(c.out("l_worked"))


if __name__ == "__main__":
    main()
