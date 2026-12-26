r"""Chapter 66: people present, with a shared cause of absence at the same mean, and skill that fades (A-1311, A-1312,
A-1319).  Raw strings only."""
import math

import common as c
import model as m

MAIN = __name__ == "__main__"
Q = c.ST["p_absent"]
W = c.A("warning")
PB, QB = float(W["epidemic_share"]), float(W["epidemic_absent"])
QG = (Q - PB * QB) / (1 - PB)


def none_present(n, shared):
    return PB * QB ** n + (1 - PB) * QG ** n if shared else Q ** n


r = c.Rep()
r.kv("absent on an ordinary day so that the mean stays", QG, ".4f")
r.line("n   nobody there, independent   with a common cause   days a year (365) each")
for n in range(1, 7):
    a, b = none_present(n, False), none_present(n, True)
    r.line(f"{n}   {a:.5f}   {b:.5f}   {365 * a:7.2f}  {365 * b:7.2f}")
r.kv("fewest for 0.99, independent", next(n for n in range(1, 20) if none_present(n, False) <= 0.01))
r.kv("fewest for 0.99, common cause", next(n for n in range(1, 20) if none_present(n, True) <= 0.01))
r.line("")
r.line("n for at least m present with probability 0.99, absent 0.15 -> " + str([m.min_headcount(k, Q, 0.99) for k in (1, 2, 3)]))
r.line("P(at least 1 of 2), (1 of 3): " + f"{m.p_at_least(2, 1, 1 - Q):.4f} {m.p_at_least(3, 1, 1 - Q):.4f}")
r.line("P(at least 3 of 3..6): " + " ".join(f"{m.p_at_least(n, 3, 1 - Q):.4f}" for n in (3, 4, 5, 6)))
r.line("")
P0, FL = c.SK["p0"], c.SK["floor"]
for k, tau in c.SK["tau_d"].items():
    T = m.refresher_interval(P0, FL, tau)
    r.line(f"{k:10s} tau {tau:6.0f} d  reaches {FL} after {T:5.0f} d; after a year {m.forget(P0, tau, 365):.2f}; half the assumed tau {m.forget(P0, tau / 2, T):.2f}")
if MAIN:
    r.save(c.out("l_people"))
