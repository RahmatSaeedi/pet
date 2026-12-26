"""WE 42-8 (N): hazard to failure frequency: a table of six intervals, the closed form, and the convolution."""
from __future__ import annotations

import math

import common as c
import model as m

Report = c.Report
EDGES = [0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.5]


def table(am, bc):
    """Rows (a1, a2, d lambda, middle, F, product) and their sum (plus the rate beyond the last edge)."""
    lam = [m.hazard(c.SOURCES, z, c.GM["pga"], 32, 32) for z in EDGES]
    rows = []
    for i in range(len(EDGES) - 1):
        mid = math.sqrt(EDGES[i] * EDGES[i + 1])
        F = float(m.ndtr(math.log(mid / am) / bc))
        rows.append([EDGES[i], EDGES[i + 1], lam[i] - lam[i + 1], mid, F, (lam[i] - lam[i + 1]) * F])
    return rows, sum(q[-1] for q in rows) + lam[-1]


def main():
    r = Report()
    lam = c.curve("pga", 32, 32)
    import numpy as np
    zs = np.logspace(math.log10(0.005), math.log10(20.0), 400)
    lz = np.array([m.hazard(c.SOURCES, z, c.GM["pga"], 32, 32) for z in zs])
    pub = []
    for am, bc in ((c.LIFE["fragility_am_g"], c.LIFE["fragility_beta"]), (0.8, 0.3)):
        rows, tot = table(am, bc)
        r.line(f"median capacity {am} g, scatter {bc}")
        r.table(["a1", "a2", "d lambda", "middle", "F", "product"], rows, [".2f", ".2f", ".2e", ".3f", ".4f", ".2e"])
        pf = m.pf_numeric(zs, lz, am, bc)
        la = m.hazard(c.SOURCES, am, c.GM["pga"], 32, 32)
        k = -(math.log(m.hazard(c.SOURCES, am * 1.001, c.GM["pga"], 32, 32)) - math.log(m.hazard(c.SOURCES, am / 1.001, c.GM["pga"], 32, 32))) / (2 * math.log(1.001))
        r.line(f"sum {tot:.3e}; convolution {pf:.3e}; lambda(A_m) = {la:.3e}; slope k = {k:.2f}; closed form {la * math.exp(0.5 * (k * bc) ** 2):.3e}")
        r.line()
        pub.append([tot, pf, la, k, la * math.exp(0.5 * (k * bc) ** 2)] + [v for q in rows for v in q])
    c.publish(we8=pub)
    r.save(c.out("we8"))


if __name__ == "__main__":
    main()
