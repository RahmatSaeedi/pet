"""WE 17-7 (N): a BEPU-style statement for the teaching ONB margin
sample all inputs, take the Wilks lower bound from 59, 93
and 124 runs (orders 1, 2, 3), compare it with the 5 % quantile of a large
reference sample, and repeat the whole study to see how the bound scatters.

Output: expected/we7_bepu.txt; plot data diagrams/data/ch17-bepu.csv."""
from __future__ import annotations

import numpy as np

import common as c
import model
from homayoun.report import Report, write_csv
from we4_onb import onb_inputs, perturbations, props, shifted


def sample_margins(x, n: int, rng) -> np.ndarray:
    """n margins with every input drawn from a normal of its 1-sd step (all
    samples at once)."""
    pert = perturbations()
    Z = rng.standard_normal((n, len(pert)))
    y = {k: np.full(n, float(v)) for k, v in x.items()}
    for q, (_, key, step, rel) in enumerate(pert):
        y = shifted(y, key, step * Z[:, q], rel, 1)
    tab = c.R("water13.nist_isobar")
    return model.onb_margin(
        y, lambda T, name: np.interp(T, tab["T_C"], tab[name]))["margin"]


def reference(x) -> np.ndarray:
    """The large sample that stands for the whole population."""
    st = c.R("ch17.bepu")
    return sample_margins(x, st["n_ref"], np.random.default_rng(st["seed"] + 2))


def gaussian_limit(x, q05: float, n: int, reps: int, rng) -> dict:
    """How often the Gaussian tolerance limit mean - k s of n runs lies on
    the right side of the true 5 % quantile, against the smallest run."""
    k = model.normal_tolerance_k(n, 0.95, 0.95)
    M = sample_margins(x, n * reps, rng).reshape(reps, n)
    lim = M.mean(axis=1) - k * M.std(axis=1, ddof=1)
    return {"k": k, "share": float(np.mean(lim <= q05)), "mean": float(lim.mean()),
            "wilks": float(np.mean(M.min(axis=1) <= q05))}


def stacked(x, z: float) -> float:
    """Margin with every input z standard deviations to its bad side."""
    y = dict(x)
    for _, key, step, rel in perturbations():
        lo, hi = (model.onb_margin(shifted(x, key, step, rel, s), props)["margin"]
                  for s in (-1, 1))
        y = shifted(y, key, z * step, rel, 1 if hi < lo else -1)
    return model.onb_margin(y, props)["margin"]


# [start: solve]
def solve():
    st = c.R("ch17.bepu")
    rng = np.random.default_rng(st["seed"])
    x = onb_inputs()
    base = model.onb_margin(x, props)["margin"]
    ref = reference(x)
    q05 = float(np.quantile(ref, 0.05))
    bounds = {}
    for N, m in zip(st["n_runs"], (1, 2, 3)):
        n = st["n_repeat_study"]
        s = np.sort(sample_margins(x, N * n, rng).reshape(n, N), axis=1)
        bounds[(N, m)] = s[:, m - 1]         # m-th smallest margin
    return base, ref, q05, bounds
# [end: solve]


def main():
    base, ref, q05, bounds = solve()
    r = Report()
    r.kv("nominal margin (K)", base, ".3f")
    r.kv("reference sample size", len(ref), "d")
    r.kv("reference mean, sd (K)", f"{ref.mean():.3f}  {ref.std(ddof=1):.3f}")
    r.kv("reference 5 % quantile (K)", q05, ".3f")
    r.kv("mean - 1.645 sd (K)", ref.mean() - 1.645 * ref.std(ddof=1), ".3f")
    r.kv("skewness of the reference", float(((ref - ref.mean()) ** 3).mean()
                                            / ref.std() ** 3), "+.2f")
    r.line()
    r.line("Wilks lower bound (m-th smallest of N), repeated studies:")
    rows = []
    for (N, m), b in bounds.items():
        rows.append([N, m, float(np.mean(b)), float(np.std(b, ddof=1)),
                     float(np.min(b)), float(np.mean(b <= q05))])
    r.table(["N", "m", "mean bound", "sd", "lowest", "P(bound <= q05)"], rows,
            ["d", "d", ".3f", ".3f", ".3f", ".4f"])
    r.line()
    x = onb_inputs()
    st = c.R("ch17.bepu")
    g = gaussian_limit(x, q05, st["n_runs"][0], st["n_repeat_study"],
                       np.random.default_rng(st["seed"] + 1))
    r.line(f"Gaussian tolerance limit of 59 runs, {st['n_repeat_study']} studies:")
    r.kv("k (95/95), mean of the limit (K)", f"{g['k']:.3f}  {g['mean']:.2f}")
    r.kv("share of studies below the 5 % quantile", g["share"], ".3f")
    r.kv("the same for the smallest of the 59 runs", g["wilks"], ".3f")
    r.line()
    r.line("every input on its bad side (worst-case stacking):")
    r.kv("margin (K) with 1, 2 standard deviations",
         f"{stacked(x, 1.0):.1f}  {stacked(x, 2.0):.1f}")
    r.save("companion/ch17/expected/we7_bepu.txt")
    edges = np.linspace(q05 - 8, q05 + 4, 49)
    cols = []
    for key in bounds:
        h, _ = np.histogram(bounds[key], edges)
        cols.append(h / (len(bounds[key]) * (edges[1] - edges[0])))
    mids = (edges[:-1] + edges[1:]) / 2
    write_csv("diagrams/data/ch17-bepu.csv", ["x", "n59", "n93", "n124"],
              [[m] + [cc[i] for cc in cols] for i, m in enumerate(mids)])


if __name__ == "__main__":
    main()
