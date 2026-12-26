r"""Lesson c-assure: a programme grows old between two reviews."""
import math

import numpy as np

import common as c
import model as m

A = c.AS

if __name__ == "__main__":
    r = c.Rep()
    lam, co, Ls = A["lam_per_year"], A["review_cost"], A["loss_scale"]
    r.table(["T, years", "valid at the end", "mean valid", "loss a year"],
            [[T, math.exp(-lam * T), m.mean_effectiveness(lam, T), m.loss_rate(lam, T, co, Ls)] for T in A["T_years"]],
            [".1f", ".3f", ".3f", ".2f"])
    T0 = m.best_interval(lam, co, Ls)
    f0 = m.loss_rate(lam, T0, co, Ls)
    r.kv("longest interval with mean 0.8", m.interval_for_target(lam, A["target_mean"]), ".3f", "a")
    r.kv("cheapest interval", T0, ".3f", "a")
    r.kv("its loss a year", f0, ".2f")
    r.kv("hand formula sqrt(2 c/(lambda L))", math.sqrt(2 * co / (lam * Ls)), ".3f", "a")
    r.line("extra loss at a multiple of the cheapest: " + ", ".join(f"{x:g}: {m.loss_rate(lam, x * T0, co, Ls) / f0 - 1:.3f}" for x in (1 / 3, 1 / 1.5, 1.5, 2, 3)))
    r.line("all n entries valid after one year: " + ", ".join(f"{n}: {math.exp(-n * lam):.3f}" for n in (1, 2, 5, 10)))
    r.line("two documents, one entry each, mean over two years: reviewed the same day and never apart "
           f"{(1 - math.exp(-2 * lam * 2)) / (2 * lam * 2):.3f}")
    rng = np.random.default_rng(c.MC["seed"])
    near, far = [], []
    for _ in range(2000):
        lam, co, Ls, sh = rng.uniform(.1, .6), rng.uniform(1, 8), rng.uniform(10, 60), int(rng.integers(3))

        def loss(T):
            t = np.linspace(0, T, 201)
            e = np.exp(-lam * t) if sh == 0 else (np.clip(1 - lam * t, 0, 1) if sh == 1 else np.exp(-(lam * t) ** 2))
            return Ls * (1 - np.trapezoid(e, t) / T) + co / T
        Ts = np.linspace(.1, 12, 240)
        v = np.array([loss(T) for T in Ts])
        i = int(v.argmin())
        if i in (0, 239):
            continue
        near += [loss(Ts[i] / 1.5) / v[i] - 1, loss(1.5 * Ts[i]) / v[i] - 1]
        far += [loss(Ts[i] / 3) / v[i] - 1, loss(3 * Ts[i]) / v[i] - 1]
    near, far = np.array(near), np.array(far)
    r.line(f"{len(near) // 2} cases, three laws of ageing: 1.5 times too short or long costs more by median {np.median(near):.3f}, "
           f"95 per cent {np.quantile(near, .95):.3f}; three times: median {np.median(far):.2f}, 5 per cent {np.quantile(far, .05):.2f}")
    r.save(c.out("l_assure"))
