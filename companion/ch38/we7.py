"""WE 38-7 (D): choosing the number of standby trains, the test interval and
the degree of diversity: hidden unavailability against test burden."""
import common as c
import model as m
from homayoun.report import Report

lam, tt = c.C["sensor_per_h"], c.TST["test_downtime_h"]
beta, beta_div = c.BETA, float(c.data.reg("reliability.diverse_beta"))
r = Report()


# [start: design]
def option(n, T, b):
    """Hidden unavailability of n parallel standby trains tested every T h
    (beta-factor common cause) and the train-hours per hour spent in test."""
    q = lam * T / 2.0
    u = m.beta_parallel(q, n, b) if n > 1 else q
    return u, n * tt / T
# [end: design]


opts = [("one train, 720 h", 1, 720.0, beta), ("two trains, 720 h", 2, 720.0, beta),
        ("two trains, 168 h", 2, 168.0, beta), ("three trains, 720 h", 3, 720.0, beta),
        ("two diverse trains, 720 h", 2, 720.0, beta_div),
        ("two diverse trains, 2160 h", 2, 2160.0, beta_div)]
rows = []
for lab, n, T, b in opts:
    u, burden = option(n, T, b)
    rows.append([lab, u, burden])
r.line(f"lam = {lam:g} /h; test downtime {tt} h; beta {beta}; diverse beta {beta_div}")
r.table(["option", "hidden U", "test burden"], rows, ["s", ".3e", ".3e"])
r.line()
u1 = rows[0][1]
for lab, u, b in rows[1:]:
    r.kv(f"{lab}: U / U(one train)", u / u1, ".4f")
r.line()
q = lam * 720 / 2
r.kv("n = 2, T = 720 h: independent term", ((1 - beta) * q) ** 2, ".3e")
r.kv("n = 2, T = 720 h: common term", beta * q, ".3e")
r.kv("common / independent", beta * q / ((1 - beta) * q) ** 2, ".0f")
r.kv("n = 3 over n = 2 (same T, beta)", option(3, 720.0, beta)[0] / option(2, 720.0, beta)[0], ".4f")
r.kv("T = 168 h over T = 720 h (n = 2)", option(2, 168.0, beta)[0] / option(2, 720.0, beta)[0], ".4f")
r.kv("burden 168 h over 720 h", option(2, 168.0, beta)[1] / option(2, 720.0, beta)[1], ".3f")
r.save(c.out("we7"))
