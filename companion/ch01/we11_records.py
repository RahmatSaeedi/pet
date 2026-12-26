"""WE 1-11 (M): closing assumption A-009 with batch records (SYNTHETIC data).

Thirty synthetic batch records (seeded; not measurements) give the practical
synthesis yield and the QC time of each batch. The program estimates mean,
standard deviation and 10th/90th percentiles, and recomputes the A_EOB of
WE 1-3 with the mean yield and with the 10th-percentile yield and the
90th-percentile QC time (the planning values).
"""
from __future__ import annotations

import math

import numpy as np

import inputs
from inputs import data, model, T_HALF_F18 as TH
from homayoun.report import Report
import we9_tornado

P = data.reg("ch01_teaching.synthetic_records")      # A-019
N = P["records"]
SEED = P["seed"]


def synthetic_records(seed=SEED):
    """Synthetic: yield ~ normal(mean, sd) clipped; QC time = base +
    gamma(shape, scale) + shift, at least the floor (register A-019)."""
    rng = np.random.default_rng(seed)
    y = np.clip(rng.normal(P["yield_mean"], P["yield_sd"], N), *P["yield_clip"])
    qc = np.maximum(P["qc_floor_min"], P["qc_base_min"]
                    + rng.gamma(P["qc_gamma_shape"], P["qc_gamma_scale_min"], N)
                    + P["qc_shift_min"])
    return y, qc


QC_TRUE = (P["qc_base_min"] + P["qc_gamma_shape"] * P["qc_gamma_scale_min"]
           + P["qc_shift_min"])                      # mean of the generator, min


def coverage(a_plan: float, m: int = 1_000_000):
    """Required activity of each record, and of m further synthetic batches
    drawn from the same generator (second seed)."""
    c = we9_tornado.central()

    def need(y, qc):
        return we9_tornado.chain(c) * (c["synthesis yield (ndc)"] / y) \
            * np.exp(math.log(2) / TH * (qc - c["QC time, min"]))
    rng = np.random.default_rng([SEED, 2])
    y2 = np.clip(rng.normal(P["yield_mean"], P["yield_sd"], m), *P["yield_clip"])
    qc2 = np.maximum(P["qc_floor_min"], P["qc_base_min"]
                     + rng.gamma(P["qc_gamma_shape"], P["qc_gamma_scale_min"], m)
                     + P["qc_shift_min"])
    return need(*synthetic_records()), need(y2, qc2)


# [start: solve]
def solve():
    y, qc = synthetic_records()
    stats = {"yield": (y.mean(), y.std(ddof=1),
                       *np.percentile(y, [10, 90])),
             "QC min": (qc.mean(), qc.std(ddof=1),
                        *np.percentile(qc, [10, 90]))}
    c = we9_tornado.central()
    a_mean = we9_tornado.chain({**c, "synthesis yield (ndc)": y.mean(),
                                "QC time, min": qc.mean()})
    a_plan = we9_tornado.chain({**c,
                                "synthesis yield (ndc)": np.percentile(y, 10),
                                "QC time, min": np.percentile(qc, 90)})
    a_reg = we9_tornado.chain(c)
    return stats, a_reg, a_mean, a_plan
# [end: solve]


def main():
    stats, a_reg, a_mean, a_plan = solve()
    r = Report()
    r.line(f"{N} SYNTHETIC batch records (seed {SEED}); not measured data")
    r.line()
    r.table(["quantity", "mean", "std", "P10", "P90"],
            [[k, *v] for k, v in stats.items()], ["s", ".3f", ".3f", ".3f", ".3f"])
    r.line()
    r.kv("A_EOB with register values", a_reg, ".0f", "MBq")
    r.kv("A_EOB with record means", a_mean, ".0f", "MBq")
    r.kv("A_EOB with P10 yield, P90 QC time", a_plan, ".0f", "MBq")
    r.kv("planning / mean", a_plan / a_mean, ".3f")
    r.line()
    each, big = coverage(a_plan)
    r.line("How many batches need more than the design point?")
    r.kv("records above it", int((each > a_plan).sum()), "d", f"of {N}")
    r.kv("90th percentile of the 30 required activities", np.percentile(each, 90), ".0f", "MBq")
    p = float(np.mean(big > a_plan))
    r.kv("share in 1e6 further synthetic batches", 100 * p, ".2f", "%")
    r.kv("  standard error of that share", 100 * math.sqrt(p * (1 - p) / big.size), ".2f", "%")
    r.line()
    r.line("Distance of the record means from the assumptions, in standard errors")
    c = we9_tornado.central()
    for name, key, true in (("yield", "synthesis yield (ndc)", P["yield_mean"]),
                            ("QC min", "QC time, min", QC_TRUE)):
        mean, sd = stats[name][:2]
        se = sd / math.sqrt(N)
        r.kv(f"{name}: assumed {c[key]:g}, records", mean, ".3f")
        r.kv("  standard error", se, ".4f")
        r.kv("  distance", abs(mean - c[key]) / se, ".1f", "standard errors")
        r.kv("  true mean of the generator", true, "g")
    r.line()
    r.line(f"The next {N} synthetic records (seed [{SEED}, 3]), and all {2 * N} together")
    y1, q1 = synthetic_records()
    y2, q2 = synthetic_records([SEED, 3])
    tab = []
    for name, a0, s1, s2 in (("yield", c["synthesis yield (ndc)"], y1, y2),
                             ("QC min", c["QC time, min"], q1, q2)):
        for label, s in (("second set", s2), ("together", np.concatenate([s1, s2]))):
            se = s.std(ddof=1) / math.sqrt(s.size)
            tab.append([f"{name}, {label}", s.mean(), se, (s.mean() - a0) / se])
    r.table(["quantity", "mean", "std. error", "distance"], tab,
            ["s", ".3f", ".4f", "+.1f"])
    r.kv("price of a QC time of 42 instead of 40 min",
         100 * (math.exp(math.log(2) / TH * 2) - 1), ".1f", "%")
    r.save("companion/ch01/expected/we11_records.txt")


if __name__ == "__main__":
    main()
