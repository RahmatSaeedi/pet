"""Lesson g-ie: initiating-event frequency as a Poisson process rate: events
in a time window, time to the first event, per-hour to per-year conversion."""
import math
import common as c
from homayoun.report import Report

r = Report()
f = c.IE["loop_per_a"]
r.line(f"loss of off-site power, teaching frequency f = {f} per year (A-743)")
r.line()
rows = []
for t in (0.25, 1.0, 5.0, 30.0):
    mean = f * t
    rows.append([t, mean, 1 - math.exp(-mean), math.exp(-mean),
                 mean * math.exp(-mean), mean ** 2 / 2 * math.exp(-mean)])
r.table(["t a", "mean N", "P(N>=1)", "P(N=0)", "P(N=1)", "P(N=2)"], rows,
        [".2f", ".3f", ".4f", ".4f", ".4f", ".4f"])
r.line()
r.kv("mean time to the first event 1/f", 1 / f, ".1f", "a")
r.kv("median time to the first event ln2/f", math.log(2) / f, ".2f", "a")
r.kv("P(N>=1 in 1 a) vs the small-f approximation f t",
     1 - math.exp(-f), ".4f")
r.kv("f t", f, ".4f")
r.line()
lam = 3.0e-5
r.line("a hazard per hour is a frequency per year after multiplying by 8766 h")
r.kv("lam = 3e-5 /h  ->  per year", lam * c.HOURS_PER_YEAR, ".4f", "/a")
r.line()
r.line("frequency of a sequence = f(IE) times conditional probabilities")
q1 = 1.3e-4        # teaching value of the shutdown-failure probability
r.kv("f x q1", f * q1, ".3e", "per year")
r.kv("mean recurrence interval 1/(f q1)", 1 / (f * q1), ".3e", "a")
r.kv("units: (1/a) x (per demand) = ", f * q1, ".3e", "1/a")
r.save(c.out("l_ie"))
