"""Lesson sec-ch35-c-integral: from dose rate to dose (decay, time, distance).
Output: expected/l_c_integral.txt"""
import math
import common as c
from common import Report, m, data


# [start: solve]
def dose_window(gamma, a0, t_half_h, r_m, t1_h, t2_h):
    """Closed form (microGy) and a trapezoid check with 20000 steps."""
    exact = m.integrated_dose(gamma, a0, t_half_h, r_m, t1_h, t2_h)
    n = 20000
    h = (t2_h - t1_h) / n
    rate = lambda t: m.point_rate(gamma, a0 * m.decay_factor(t_half_h, t), r_m)
    trap = h * (0.5 * rate(t1_h) + sum(rate(t1_h + i * h) for i in range(1, n))
                + 0.5 * rate(t2_h))
    return exact, trap
# [end: solve]


def main():
    g = c.gamma_f18()
    p = c.f18()
    th = p["t_half_h"]
    tau = m.tau_h(th)
    r = Report()
    r.kv("Gamma F-18 (uGy m2/(MBq h))", g, ".4f")
    r.kv("half-life (h)", th, ".4f")
    r.kv("mean life tau (h)", tau, ".4f")
    r.kv("total dose 0 -> infinity, 250 MBq, 1 m (uGy)",
         m.integrated_dose(g, 250.0, th, 1.0, 0.0, None), ".2f")
    r.kv("check Gamma A tau / r2 (uGy)", g * 250.0 * tau, ".2f")
    r.line()
    r.line("fraction of the total delivered before t (physical decay only)")
    rows = [[t, 1 - math.exp(-t / tau)] for t in (0.5, 1.0, 2.0, 4.0, 6.0, 12.0)]
    r.table(["t (h)", "fraction"], rows, [".1f", ".4f"])
    r.line()
    ex, tr = dose_window(g, 250.0, th, 1.0, 1.0, 3.0)
    r.kv("window 1 h -> 3 h, closed form (uGy)", ex, ".4f")
    r.kv("window 1 h -> 3 h, trapezoid (uGy)", tr, ".4f")
    r.kv("relative difference", tr / ex - 1, ".2e")
    r.line()
    r.line("dose from 1 h on, 250 MBq at t=0, by distance (uGy)")
    rows = [[d, m.integrated_dose(g, 250.0, th, d, 1.0, None)] for d in (0.5, 1.0, 2.0)]
    r.table(["r (m)", "dose (uGy)"], rows, [".1f", ".2f"])
    r.line()
    r.line("same dose from a 109.77 min half-life vs a 6.65 d half-life")
    r.kv("ratio tau(Lu-177)/tau(F-18)", data.half_life("Lu-177", "h") / th, ".1f")
    r.save("companion/ch35/expected/l_c_integral.txt")


if __name__ == "__main__":
    main()
