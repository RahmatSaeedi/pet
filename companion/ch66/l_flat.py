r"""Chapter 66: hazard of the three lists by age window, and the cost of renewal
counted from the lists.  Raw strings only."""
import common as c
import l_quarter as q

MAIN = __name__ == "__main__"
WIN = ((0, 60), (60, 120), (120, 10 ** 9))


def windows(ages):
    out = []
    for a, b in WIN:
        n = sum(a < x <= b for x in ages)
        d = sum(min(x, b) - a for x in ages if x > a)
        out.append((n, d, n / d))
    return out


r = c.Rep()
r.line("Failures / days run by age window (working days)")
for nm, ages in q.AGES.items():
    r.line(f"{nm:7s}" + "   ".join(f"{a}-{b if b < 1e6 else 'end'}: {n}/{d} = {h:.4f}" for (a, b), (n, d, h) in zip(WIN, windows(ages))))
r.line("")
r.line("Washer list: failures before T, days run, cost per 100 d in planned renewals, if a failure costs 4 / 8")
for T in (30, 40, 60, 77, 100, 120, 200):
    A = q.AGES["washer"]
    f, d = sum(x <= T for x in A), sum(min(x, T) for x in A)
    r.line(f"  T {T}: {f} of 10, {d} d; " + " ".join(f"{100 * (10 - f + cc * f) / d:.2f}" for cc in (2, 4, 8)) + "   (ratio 2, 4, 8)")
r.line("never:  " + " ".join(f"{100 * cc / 120:.2f}" for cc in (2, 4, 8)))
for nm in ("card", "valve"):
    r.line(f"{nm}: cost per 100 d at T = 60, ratio 2 4 8: " + " ".join(f"{100 * (10 - f + cc * f) / d:.2f}" for f, d in [(sum(x <= 60 for x in q.AGES[nm]), sum(min(x, 60) for x in q.AGES[nm]))] for cc in (2, 4, 8)))
if MAIN:
    r.save(c.out("l_flat"))
