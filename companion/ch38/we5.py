"""WE 38-5 (N): two repairable units with one or two repair crews; transient
by matrix exponential and by direct integration of the balance equations."""
import numpy as np
from scipy.integrate import solve_ivp
import common as c
import model as m
from homayoun.report import Report

lam, mu = 1 / 40.0, 1 / 1.2
r = Report()


# [start: generator]
def rhs_factory(crews):
    q = np.zeros((3, 3))
    for j in range(2):
        q[j, j + 1] = (2 - j) * lam
        q[j + 1, j] = min(j + 1, crews) * mu
    for j in range(3):
        q[j, j] = -q[j].sum()
    return lambda t, p: p @ q
# [end: generator]


r.line("P(both down) against time, all up at t = 0 (units: working days)")
rows = []
for t in (0.5, 1.0, 2.0, 5.0, 10.0, 30.0):
    row = [t]
    for crews in (2, 1):
        ex = m.birth_death_state(lam, mu, 2, crews, t=t)[2]
        sol = solve_ivp(rhs_factory(crews), (0, t), [1.0, 0, 0], rtol=1e-10, atol=1e-14)
        row += [ex, sol.y[2, -1]]
    rows.append(row)
r.table(["t d", "2 crews expm", "2 crews ODE", "1 crew expm", "1 crew ODE"], rows,
        [".1f", ".4e", ".4e", ".4e", ".4e"])
r.line()
for crews in (2, 1):
    ss = m.birth_death_state(lam, mu, 2, crews)
    r.kv(f"steady P(2 down), {crews} crew(s)", ss[2], ".5e")
x = lam / mu
r.kv("hand: pi2 = x^2/(1+x)^2, two crews", x * x / (1 + x) ** 2, ".5e")
r.kv("hand: pi2 = 2x^2/(1+2x+2x^2), one crew", 2 * x * x / (1 + 2 * x + 2 * x * x), ".5e")
d = np.abs(np.array([rw[1] - rw[2] for rw in rows] + [rw[3] - rw[4] for rw in rows])).max()
r.kv("largest |expm - ODE| in the table", d, ".1e")
c.publish(we5_ode=d, we5_ss=m.birth_death_state(lam, mu, 2, 2)[2], we5_hand=x * x / (1 + x) ** 2)
r.save(c.out("we5"))
