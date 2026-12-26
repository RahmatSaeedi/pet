r"""The puzzle with other numbers.  Eleven inputs (volume, two pressures, length of the weekend, two
diameters, opening time and interval of the drain, discharge coefficient, length of the test, division
of the gauge), each multiplied by its own factor between 1-x and 1+x (uniform, independent)."""
import random

import common as c
import l_a_puzzle as pz
from homayoun.report import Report

N, SEED = 20000, 5656
KEYS = ("fail", "hole", "drain", "pair", "blind", "small", "store")
COND = ("pair", "hole", "blind")                    # counted again only over the sets whose laboratory is closed on Monday


def test(z):
    b, h, d = pz.ring(z), pz.ring(z, drain=False), pz.ring(z, hole=False)
    t = z["t_off"]
    fail = b["t"] < t
    one = pz.flow(b["p1"], z["drain"], z["Cd"]) * z["open_s"] * c.P0 / z["V"] / 1e5
    drop = b["qh"] / 6e4 * z["minutes"] * 60 * c.P0 / z["V"] / 1e5 + one
    big = pz.ring(dict(z, V=z["V"] * 2.4 / 1.4))
    return dict(fail=fail, hole=h["t"] >= t, drain=d["t"] >= t, pair=fail and h["t"] >= t and d["t"] >= t, blind=drop < z["div"],
                small=b["q"] < 0.02 * c.hv(56, "air.capacity_free_L_min"), store=big["t"] >= t)


if __name__ == "__main__":
    r = Report()
    r.line(f"{N} random sets for each range, seed {SEED}; shares in percent of the sets")
    pub = {}
    for x in (0.10, 0.25, 0.50):
        rng = random.Random(SEED)
        n, k_f = dict.fromkeys(KEYS, 0), dict.fromkeys(COND, 0)
        done = 0
        for _ in range(N):
            z = {k: v * rng.uniform(1 - x, 1 + x) for k, v in pz.BASE.items()}
            if z["p2"] >= z["p1"]:                       # the ring starts below the damper pressure: no weekend to compute
                continue
            done += 1
            got = test(z)
            for k, v in got.items():
                n[k] += v
            for k in COND:
                k_f[k] += got["fail"] and got[k]
        r.line(f"+/-{100 * x:.0f} %: {done} sets with p1 > p2")
        for k in KEYS:
            r.kv("   " + k, 100 * n[k] / done, ".1f", "%")
            pub[f"rnd{100 * x:.0f}_{k}"] = 100 * n[k] / done
        for k in COND:
            r.kv("   closed on Monday, and " + k, 100 * k_f[k] / n["fail"], ".1f", "%")
            pub[f"rnd{100 * x:.0f}_c_{k}"] = 100 * k_f[k] / n["fail"]
        pub[f"rnd{100 * x:.0f}_n"] = done
    r.line()
    r.line("one input at a time: fails with both AND lasts with each alone?")
    rows = []
    for k in pz.BASE:
        rows.append([k] + ["yes" if test(dict(pz.BASE, **{k: pz.BASE[k] * f}))["pair"] else "no" for f in (0.5, 0.75, 0.9, 1.1, 1.25, 1.5)])
    r.table(["input", "x0.5", "x0.75", "x0.9", "x1.1", "x1.25", "x1.5"], rows, ["s"] * 7)
    r.save(c.out("l_a_random"))
    c.publish(**pub)
