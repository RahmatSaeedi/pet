r"""Lesson e-learn: findings that come back; findings of one organisation against findings between two."""
import numpy as np

import common as c
import model as m

L = c.LE

if __name__ == "__main__":
    r = c.Rep()
    f, cl, rr = L["f_new"], L["c_close"], L["r_recur"]
    B = m.backlog_series(f, cl, rr, 0.0, 12)
    r.line("open findings just after each exercise, from an empty list: " + " ".join(f"{x:.1f}" for x in B))
    r.line("same, no finding comes back: " + " ".join(f"{x:.1f}" for x in m.backlog_series(f, cl, 0.0, 0.0, 12)))
    Bs = m.backlog_fixed_point(f, cl, rr)
    r.kv("steady, just after an exercise", Bs, ".2f")
    r.kv("steady, just before the next", Bs - f, ".2f")
    r.kv("closed each period, came back each period", f"{cl * Bs:.2f}, {cl * rr * Bs:.2f}")
    r.kv("twin with half coming back: closing share", f / (Bs * 0.5), ".3f")
    r.line()
    a, b = m.backlog_fixed_point(L["f_single"], L["c_single"], rr), m.backlog_fixed_point(L["f_pair"], L["c_pair"], rr)
    r.line(f"new each period: {L['f_single']:g} inside one, {L['f_pair']:g} between two; closing shares {L['c_single']}, {L['c_pair']}")
    r.kv("steady open: inside, between", f"{a:.2f}, {b:.2f}; between is {b / (a + b):.3f} of the list, {L['f_pair'] / f:.3f} of the new")
    r.line("condition: between is over-represented if and only if c(1-r) is smaller for it")
    # findings inside one organisation come back far more often: the direction turns
    a2, b2 = m.backlog_fixed_point(L["f_single"], L["c_single"], .8), m.backlog_fixed_point(L["f_pair"], L["c_pair"], rr)
    r.line(f"returns 0.8 inside, {rr} between: between is {b2 / (a2 + b2):.3f} of the list")
    # single findings followed one by one; reopening happens before the next exercise, count just before and just after
    rng = np.random.default_rng(c.MC["seed"])
    x, aft, bef = np.zeros(4000, int), [], []
    for t in range(400):
        k = rng.binomial(x, cl)
        x = x - k + rng.binomial(k, rr)
        y = x + rng.poisson(f, 4000)
        if t >= 60 and t % 20 == 0:
            bef.append(x.mean())
            aft.append(y.mean())
        x = y
    r.line(f"followed one by one: just before {np.mean(bef):.2f}, just after {np.mean(aft):.2f}")
    r.save(c.out("l_learn"))
