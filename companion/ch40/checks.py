"""Second routes of Chapter 40: every row says what the second route does
differently. All inputs come from the register. Output: expected/checks.json,
checks.txt (read by gen_tables.py)."""
import json
import os
import numpy as np
import common as c
from common import Report, m, ROOT

SEED, NS = 40, 400000


def rows():
    out, rng = [], np.random.default_rng(SEED)

    def add(name, a, b, indep):
        out.append({"name": name, "a": float(a), "b": float(b),
                    "rel": float((a - b) / b), "indep": indep})

    ch = c.reg("chain_links")
    p, n = ch["reference_p"], ch["reference_n"]
    add("chain_product", (rng.random((NS, n)) < p).all(axis=1).mean(),
        m.chain_product([p] * n), "sampling")
    # the least favourable dependence: the n wrong cases never fall together
    u = rng.random(NS)
    add("chain_bound", 1 - (u < n * (1 - p)).mean(), m.chain_bonferroni([p] * n), "sampling")
    d = c.reg("defence")
    q, k, b = d["q"], d["n_levels"], 0.10
    big = 4_000_000
    shared = rng.random(big) < b * q
    alone = (rng.random((big, k)) < (1 - b) * q).all(axis=1)
    add("levels_beta", (shared | alone).mean(), m.levels_fail_beta(q, k, b), "sampling")
    bad = np.zeros(100, bool)
    bad[:5] = True
    seen = [bad[rng.permutation(100)[:45]].any() for _ in range(20000)]
    add("sample_finite", np.mean(seen), m.detect_finite(100, 5, 45), "sampling")
    f = c.reg("inspection")["defect_fractions"][1]
    first = next(i for i in range(1, 500) if 1 - (1 - f) ** i >= 0.95)
    add("sample_size", m.sample_for_detection(f, 0.95), first, "stepping")
    v = c.reg("margin")
    s = [v[x] for x in ("analysis", "instrument", "drift")]
    z = sum(rng.normal(0, x, NS) for x in s) + v["response"]     # the delay is no scatter
    add("rss", np.sqrt(((z - v["response"]) ** 2).mean()) + z.mean(), m.allowance(s, [v["response"]]), "sampling")
    g = c.reg("graded")
    x = np.linspace(0, 40, 400001)
    y = g["cost_per_unit"] * x + 1000 * np.exp(-g["k_per_unit"] * x)
    add("graded_optimum", m.rigor_optimum(1000, g["k_per_unit"], g["cost_per_unit"]),
        x[y.argmin()], "grid")
    w = c.reg("psr")
    t = np.linspace(0.5, 30, 295001)
    y = w["review_cost"] / t + w["cost_per_change_year"] * w["changes_per_year"] * t / 2
    add("psr_T_star", m.psr_optimum(w["review_cost"], w["cost_per_change_year"],
                                    w["changes_per_year"]), t[y.argmin()], "grid")
    r = c.reg("review")
    q0, rho = r["first_round_questions"], r["residual_fraction"]
    add("review_total", sum(q0 * rho ** i for i in range(60)), m.review_total(q0, rho), "sum")
    return out


def main():
    rs = rows()
    with open(os.path.join(ROOT, "companion", "ch40", "expected", "checks.json"),
              "w", encoding="utf-8", newline="\n") as fh:
        json.dump(rs, fh, indent=1)
    r = Report()
    r.line("second route against the formula of the chapter")
    for x in rs:
        r.line(f"{x['name']:<16}{x['a']:12.6g}{x['b']:12.6g}{100 * x['rel']:+9.3f} %  {x['indep']}")
    r.save("companion/ch40/expected/checks.txt")


if __name__ == "__main__":
    main()
