"""Lesson sec-ch36-c-functions: the three safety functions with the book's
own numbers: reactivity (the dollar and the benchmark scram), heat removal
(decay heat after one cycle, Chapter 22), confinement (barrier count).
Output: expected/l_c_functions.txt"""
import numpy as np
import common as c
from common import Report, data, m


# [start: solve]
def scram_table(times):
    """Fission power after the benchmark scram, Ch 12 reference solver."""
    m12 = c.ch12()
    D = c.beta_eff()
    kin = c.ch13_common().kin()
    delay = float(data.reg("hrr_kin12.tr_trip_delay"))
    dur = float(data.reg("hrr_kin12.tr_scram_time"))
    worth = float(data.reg("hrr_kin12.tr_scram_worth")) * D
    rho = lambda t: -worth * min(max((t - delay) / dur, 0.0), 1.0)
    sol = m12.solve(rho, kin, max(times), t_eval=np.array(times),
                    max_step=0.05)
    w = c.ch22()
    decay = w.ratio(np.array(times))
    return sol.n, decay
# [end: solve]


def main():
    r = Report()
    D = c.beta_eff()
    r.kv("beta_eff (ANL LEU, the book's dollar)", D, ".6f")
    r.kv("benchmark ramp 1.50 $ in reactivity", 1.5 * D, ".5f", "dk/k")
    r.kv("benchmark scram worth 10 $", 10.0 * D, ".5f", "dk/k")
    r.line()
    t = [0.0, 1.0, 2.0, 2.5, 5.0, 10.0, 60.0, 600.0]
    n, dec = scram_table(t)
    r.line("after the benchmark scram from full power (fractions of P0)")
    r.table(["t (s)", "fission", "decay", "total", "decay share"],
            [[a, b, d, b + d, d / (b + d)] for a, b, d in zip(t, n, dec)],
            [".1f", ".5f", ".5f", ".5f", ".3f"])
    r.line()
    P0 = c.P_NOM
    r.kv("decay power at t = 0 (1 cycle)", dec[0] * P0 / 1e3, ".1f", "kW")
    r.kv("decay power at 1 h", c.ch22().ratio(np.array([3600.0]))[0] * P0 / 1e3,
         ".1f", "kW")
    r.kv("barriers in the pool-reactor chain", len(c.a36("barrier_escape")), "d")
    r.save(c.out("l_c_functions"))


if __name__ == "__main__":
    main()
