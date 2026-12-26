"""Lesson sec-ch35-c-levers: the three levers time, distance and shielding on
one task, the marginal value of a centimetre, and where inverse-square fails.
Output: expected/l_c_levers.txt"""
import math
import common as c
from common import Report, m, data


# [start: solve]
def task_dose(g, a_mbq, r_m, seconds, transmission=1.0):
    """Dose (uGy) of one task: rate Gamma A / r^2 times T times time."""
    return m.point_rate(g, a_mbq, r_m) * transmission * seconds / 3600.0


def levers(g, p):
    base = task_dose(g, p["activity_MBq"], p["distance_m"], p["seconds"])
    rows = [["base", base, 1.0],
            ["time halved", task_dose(g, p["activity_MBq"], p["distance_m"],
                                      p["seconds"] / 2), 0.5],
            ["distance x2", task_dose(g, p["activity_MBq"],
                                      2 * p["distance_m"],
                                      p["seconds"]), 0.25],
            ["shield T=0.1", task_dose(g, p["activity_MBq"], p["distance_m"],
                                       p["seconds"], 0.1), 0.1]]
    return base, rows
# [end: solve]


def main():
    p = data.reg("ch35.lever_task")
    g = c.gamma_f18()
    r = Report()
    base, rows = levers(g, p)
    r.kv("Gamma (uGy m2/(MBq h))", g, ".4f")
    r.kv("base task: 250 MBq, 0.40 m, 45 s (uGy)", base, ".3f")
    r.line()
    r.table(["lever", "dose (uGy)", "factor"], [[a, b, d] for a, b, d in rows],
            ["", ".3f", ".2f"])
    r.line()
    r.line("distance needed to match a shield of T = 0.1")
    r.kv("r2 / r1 = 1 / sqrt(T)", 1 / math.sqrt(0.1), ".3f")
    r.line()
    r.line("dose against distance (250 MBq, 45 s)")
    tab = []
    for d in (0.1, 0.2, 0.3, 0.4, 0.6, 1.0, 2.0):
        dose = task_dose(g, p["activity_MBq"], d, p["seconds"])
        far = task_dose(g, p["activity_MBq"], d + 0.1, p["seconds"])
        tab.append([d, dose, dose - far, 1.0 - far / dose])
    r.table(["r (m)", "dose", "saved by +0.1 m", "share saved"], tab,
            [".2f", ".3f", ".3f", ".3f"])
    r.line()
    t_b, t_n = p["tongs_baseline_m"], p["tongs_distance_m"]
    r.kv("tongs: 0.10 m -> 0.30 m, dose factor", (t_b / t_n) ** 2, ".4f")
    r.line()
    r.line("point model against 4 cm line source (ratio point/line)")
    L = p["line_length_cm"] / 100.0
    rows2 = []
    for d_cm in (1.0, 1.5, 3.0, 5.0, 10.0, 20.0, 40.0):
        d = d_cm / 100.0
        pt = m.point_rate(g, p["activity_MBq"], d)
        ln = m.line_rate(g, p["activity_MBq"], L, d)
        rows2.append([d_cm, pt / ln])
    r.table(["d (cm)", "point / line"], rows2, [".1f", ".4f"])
    r.save("companion/ch35/expected/l_c_levers.txt")


if __name__ == "__main__":
    main()
