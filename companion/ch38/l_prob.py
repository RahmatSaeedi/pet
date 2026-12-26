"""Lesson c-prob: probability by counting channels (conditional probability,
total probability, Bayes). A teaching test of a protection channel: a hidden
fault is present with probability f; a test raises an alarm for a faulty
channel with probability s and for a healthy one with probability a.
All three numbers are teaching values (the lesson states them)."""
import common as _c  # noqa: F401  (sets sys.path)
from homayoun.report import Report

N = 100000          # channels imagined
f, s, a = 1.0e-3, 0.95, 0.02


# [start: bayes]
def counts(n=N):
    faulty = n * f
    healthy = n - faulty
    return {"faulty+alarm": faulty * s, "faulty+quiet": faulty * (1 - s),
            "healthy+alarm": healthy * a, "healthy+quiet": healthy * (1 - a)}


def p_fault_given_alarm():
    p_alarm = f * s + (1 - f) * a           # law of total probability
    return f * s / p_alarm, p_alarm         # Bayes: P(F|A) = P(A|F)P(F)/P(A)
# [end: bayes]


r = Report()
r.line(f"{N} channels; P(fault)={f}, P(alarm|fault)={s}, P(alarm|ok)={a}")
r.line()
c = counts()
r.table(["group", "channels"], [[k, v] for k, v in c.items()], ["s", ".1f"])
r.line()
pf, pa = p_fault_given_alarm()
r.kv("P(alarm)", pa, ".5f")
r.kv("P(fault | alarm)", pf, ".5f")
r.kv("check: faulty+alarm / all alarms",
     c["faulty+alarm"] / (c["faulty+alarm"] + c["healthy+alarm"]), ".5f")
r.kv("P(fault | quiet)", c["faulty+quiet"] / (c["faulty+quiet"] + c["healthy+quiet"]), ".3e")
# two independent channels both faulty
r.line()
r.kv("P(both of two channels faulty), independent", f * f, ".1e")
r.kv("same, if a shared cause doubles the chance (P(B|A)=0.1)", f * 0.1, ".1e")
r.save(_c.out("l_prob"))
