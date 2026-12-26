"""WE 51-5: two and three isolation dampers with a common cause (A-1019, tag c)."""
import common as c
from homayoun.report import Report

W = c.R("we51")
Q, beta = W["damper_Q"], W["damper_beta"]
r = Report()
# [start: solve]
def approx(n):
    return ((1 - beta) * Q) ** n + beta * Q
def exact(n):
    return beta * Q + (1 - beta * Q) * ((1 - beta) * Q) ** n
# [end: solve]
r.kv("Q per damper", Q, ".3e")
r.kv("beta", beta, ".3f")
for n in (2, 3, 4):
    r.line(f"  n={n}: Q^n {Q ** n:.3e} approx {approx(n):.5e} exact {exact(n):.5e}")
    r.line(f"       approx / exact - 1 = {approx(n) / exact(n) - 1:+.2e}")
r.kv("floor beta Q", beta * Q, ".3e")
r.kv("worth of the third damper: approx(2)/approx(3)", approx(2) / approx(3), ".5f")
r.kv("worth of the third damper: exact(2)/exact(3)", exact(2) / exact(3), ".5f")
r.kv("diverse pair, beta = beta/5, exact", (lambda b: b * Q + (1 - b * Q) * ((1 - b) * Q) ** 2)(beta / 5), ".4e")
r.kv("gain of the diverse pair over the identical pair", exact(2) / (lambda b: b * Q + (1 - b * Q) * ((1 - b) * Q) ** 2)(beta / 5), ".3f")
r.save(c.out("we5"))
c.publish(we5_a2=approx(2), we5_e2=exact(2), we5_a3=approx(3), we5_e3=exact(3))
