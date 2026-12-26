"""WE 36-7 (A): adiabatic time for the pool to reach boiling, against the
starting temperature: t_100 from the energy E(t) = C (100 - T0).
Output: expected/we7_grace.txt"""
import numpy as np
import common as c
from common import Report, data
import l_e_dec as ld


# [start: solve]
def vs_T0():
    d = ld.pool()
    M = d["rho"] * d["V"]
    out = []
    for T0 in (25.0, d["T0"], 50.0, 70.0):
        E = M * d["cp"] * (d["Tb"] - T0)
        t = ld.time_for(E) if E < c.ch22().energy(1.0e8) else None
        t2 = ld.time_for_energy(E, "eq", True)
        out.append((T0, E / 1e9, None if t is None else t / 86400.0,
                    t2 / 86400.0))
    return out
# [end: solve]


def main():
    r = Report()
    out = vs_T0()
    r.table(["start C", "energy GJ", "one cycle (d)", "eq. core + rack (d)"],
            [[a, b, "never" if t is None else f"{t:.1f}", t2]
             for a, b, t, t2 in out], [".1f", ".2f", "s", ".1f"])
    base = [o for o in out if abs(o[0] - 38.0) < 1e-9]
    r.line()
    if base:
        r.kv("t(70)/t(38) (base: t at the register start)",
             out[-1][2] / base[0][2], ".3f")
    r.save(c.out("we7_grace"))


if __name__ == "__main__":
    main()
