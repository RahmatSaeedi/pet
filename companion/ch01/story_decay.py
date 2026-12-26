"""Numbers and plot data of the decay lesson (sec-ch01-c-decay).

Outputs: companion/ch01/expected/story_decay.txt
         diagrams/data/ch01-dots.csv  (100 simulated nuclei after 0..3 half-lives)
"""
from __future__ import annotations

import math

import numpy as np

import inputs
from inputs import data, T_HALF_F18 as TH
from homayoun.report import Report, write_csv

SEED = 1104          # fixed, so the printed picture never changes
SIDE = 10            # a 10 x 10 crowd


def crowd(seed: int = SEED, n: int = SIDE * SIDE):
    """Decay times of n nuclei in half-lives: memoryless, so exponential."""
    rng = np.random.default_rng(seed)
    return rng.exponential(1 / math.log(2), n)


def main():
    t = crowd()
    rows = []
    for panel in range(4):
        for i, ti in enumerate(t):
            rows.append([panel, i % SIDE, i // SIDE, int(ti > panel)])
    write_csv("diagrams/data/ch01-dots.csv", ["panel", "x", "y", "alive"], rows)

    lam = math.log(2) / TH
    r = Report()
    r.line(f"The syringe on the road: F-18, T1/2 = {TH} min")
    r.kv("lambda", lam, ".6f", "1/min")
    r.kv("lambda t for 150 min (11:30 to 14:00)", lam * 150, ".4f")
    r.kv("left after 150 min", math.exp(-lam * 150), ".4f")
    r.kv("correction factor, 150 min", math.exp(lam * 150), ".4f")
    r.kv("activity at 11:30 for 250 MBq at 14:00, decay only", 250 * math.exp(lam * 150), ".1f", "MBq")
    r.kv("left after 60 min", math.exp(-lam * 60), ".4f")
    r.kv("left after 180 min", math.exp(-lam * 180), ".4f")
    r.kv("C-11 to F-18 activity, same number of nuclei", TH / data.half_life("C-11", "min"), ".2f")
    r.line()
    r.line(f"100 simulated nuclei (seed {SEED}): still there after 0, 1, 2, 3 half-lives")
    r.line("  " + ", ".join(str(int((t > k).sum())) for k in range(4)))
    r.save("companion/ch01/expected/story_decay.txt")


if __name__ == "__main__":
    main()
