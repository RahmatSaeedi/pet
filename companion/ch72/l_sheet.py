r"""Chapter 72, the puzzle: 2000 MBq, eight patients, 250 MBq each.  The answer, and what stands when inputs change."""
import math

import common as c
import model as m

N, D, DT, A0 = c.PZ["patients"], c.PZ["dose_MBq"], c.PZ["interval_min"], c.PZ["total_MBq"]


def answer(half=c.F18, dt=DT, n=N):
    return m.served(A0 / D, dt, half, n)


def cases(kind, w, n=c.PZ["mc_n"], seed=c.PZ["seed"]):
    """Share of cases with <= 4, 5, 6 and >= 7 full patients."""
    g, cnt = m.rng(seed), {}
    for _ in range(n):
        dts, doses, loss, late = [DT] * N, [D] * N, 0.0, 0.0
        if kind in ("interval", "together"):
            dts = [DT * (1 + g.uniform(-w, w))] * N
        if kind in ("each", "all"):                                 # one rule: every gap and every amount by itself
            dts = [x * (1 + g.uniform(-w, w)) for x in dts]
        if kind in ("dose", "all"):
            doses = [D * (1 + g.uniform(-w, w)) for _ in range(N)]
        if kind == "together":                                      # one factor for all gaps, one for all amounts
            doses = [D * (1 + g.uniform(-w, w))] * N
        if kind == "loss":
            loss = g.uniform(0, w)
        if kind == "late":
            late = g.uniform(0, w)
        a = A0 * 2 ** (-late / c.F18)
        k = 0
        for d, x in zip(doses, dts):
            need = d / (1 - loss)
            if a < need:
                break
            a, k = (a - need) * 2 ** (-x / c.F18), k + 1
        cnt[k] = cnt.get(k, 0) + 1
    return {j: cnt.get(j, 0) / n for j in range(N + 1)}


KINDS = [("interval", 0.10), ("interval", 0.25), ("each", 0.25), ("dose", 0.20), ("loss", 0.10), ("late", 30.0), ("all", 0.10), ("all", 0.25), ("together", 0.25)]

if __name__ == "__main__":
    r = c.Rep()
    r.line("Puzzle: 2000 MBq at the first injection, 8 patients, 250 MBq each, every 30 min")
    for k in range(N):
        r.line(f"  patient {k + 1}: share {m.share(k, DT, c.F18):.3f}  sum {m.total(k + 1, DT, c.F18):.3f}  needs {D * m.total(k + 1, DT, c.F18):7.1f} MBq at the start")
    n, left = m.walk(A0, [D] * N, DT, c.F18)
    r.line(f"full amounts: {answer()}; walking through the day: {n}, left at the sixth turn {left:.1f} MBq = {left / D:.3f} of one amount")
    r.line(f"needed for all eight {D * m.total(N, DT, c.F18):.0f} MBq = {m.total(N, DT, c.F18) / N:.3f} times; 30 min earlier {D * m.total(N, DT, c.F18) * m.share(1, DT, c.F18):.0f}")
    lo, hi = m.interval_range(5, N, c.F18)
    r.line(f"five for intervals from {lo:.2f} to {hi:.2f} min; interval/half-life {lo / c.F18:.4f} to {hi / c.F18:.4f}; half-life {DT / (hi / c.F18):.1f} to {DT / (lo / c.F18):.1f} min")
    for x in (1, 5, 10, 15, 20, 30, 45, 60):
        r.line(f"  interval {x:3d} min: {answer(dt=x)} full, needed {D * m.total(N, x, c.F18):.0f}")
    lo7, hi7 = m.interval_range(7, N, c.F18)
    r.line(f"seven up to {hi7:.2f} min, from {lo7:.2f}")
    for nm, h in (("C-11", c.C11), ("F-18", c.F18), ("Zr-89", c.ZR89)):
        r.line(f"  {nm}: {answer(half=h)} full, needed {D * m.total(N, DT, h):.0f} MBq ({m.total(N, DT, h) / N:.3f} times)")
    for q in (2, 4, 6, 8, 10, 12, 16):
        r.line(f"  sheet for {q} patients, {q} x 250 MBq: {m.served(q, DT, c.F18, q)} full")
    need5 = D * m.total(5, DT, c.F18)
    r.line(f"needed for five {need5:.2f} MBq = {need5 / A0:.4f} of the vial; F-18 falls to that in {c.F18 * math.log2(A0 / need5):.2f} min; spare {A0 - need5:.1f}")
    n, left = m.walk(A0, [D] * N, DT, c.ZR89)
    r.line(f"Zr-89: {n} full; left for the next {left:.1f} MBq, {100 * (1 - left / D):.1f} % short; three days unnoticed: factor {2 ** (-3 * 1440 / c.ZR89):.3f}")
    for kind, w in KINDS:
        s = cases(kind, w)
        r.line(f"  {kind} {w}: " + "  ".join(f"{k}:{v:.3f}" for k, v in s.items() if v))
    r.save(c.out("l_sheet"))
