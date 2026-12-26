"""Two results of the chapter looked at by a second method.

(1) The Doppler coefficient of the cell against that of the core, and
(2) the water of the flux trap,
both from our own Monte Carlo calculation with FRESH fuel. The program, its
printed results and a note on the data are in research/ch13-checks/ (core)
and research/ch09-montecarlo/ (cell); they are not run again here, only read.
The trap value of the two-group model is read BY NAME from Chapter 11.
"""
from __future__ import annotations

import math
import os
import re

import we9_xenon
from common import HERE, dollar
from homayoun.report import Report
from l_target import ch11_line

ROOT = os.path.dirname(os.path.dirname(HERE))


def k_of(path: str, *words: str, without: tuple[str, ...] = ()) -> tuple[float, float]:
    """(k, its standard deviation) of the one run whose command line has
    every word and none of the excluded ones."""
    hits = []
    with open(os.path.join(ROOT, path), encoding="utf-8") as fh:
        for line in fh:
            m = re.match(r"(.*) -> k = ([\d.]+) \+- ([\d.]+)", line)
            if m:
                args = m.group(1).split()
                if all(w in args for w in words) and not any(
                        a.startswith(w) for a in args for w in without):
                    hits.append((float(m.group(2)), float(m.group(3))))
    if len(hits) != 1:
        raise KeyError(f"{path}: {len(hits)} runs for {words}")
    return hits[0]


# [start: solve]
def solve():
    core, cell = "research/ch13-checks/results-core.txt", "research/ch09-montecarlo/"
    cold = k_of(core, "geo=core", without=("u8", "ht"))
    hot = k_of(core, "geo=core", "u8=U238_600")
    trap = k_of(core, "geo=core", "ht=0.9")
    c0 = k_of(cell + "results-cell.txt", "fuel=leu", "n=600000")
    c1 = k_of(cell + "results-core-box-fuels.txt", "geo=cell", "u8=U238_600")

    def doppler(a, b, dT=600.0 - 294.0):
        return (math.log(b[0] / a[0]) / dT * 1e5,
                math.hypot(a[1] / a[0], b[1] / b[0]) / dT * 1e5)
    d_core, d_cell = doppler(cold, hot), doppler(c0, c1)
    ratio = d_cell[0] / d_core[0]
    s_ratio = abs(ratio) * math.hypot(d_cell[1] / d_cell[0], d_core[1] / d_core[0])
    d_trap = (1 / cold[0] - 1 / trap[0]) * 1e5
    s_trap = math.hypot(cold[1] / cold[0] ** 2, trap[1] / trap[0] ** 2) * 1e5
    return dict(cold=cold, hot=hot, trap=trap, c0=c0, c1=c1, d_core=d_core,
                d_cell=d_cell, ratio=(ratio, s_ratio), d_trap=(d_trap, s_trap),
                ch11=ch11_line("exact drho", "we8_displacement.txt"))
# [end: solve]


def main():
    s = solve()
    rep = Report()
    rep.line("Monte Carlo with fresh fuel: k and its standard deviation")
    for name, key in (("cell, U-238 at 294 K", "c0"), ("cell, U-238 at 600 K", "c1"),
                      ("core, U-238 at 294 K", "cold"), ("core, U-238 at 600 K", "hot"),
                      ("core, trap water 10 % less dense", "trap")):
        rep.kv(name, f"{s[key][0]:.5f} +- {s[key][1]:.5f}")
    rep.line()
    rep.line("d ln k / dT of the fuel temperature, 294 to 600 K, 1e-5/K")
    rep.kv("cell", f"{s['d_cell'][0]:.2f} +- {s['d_cell'][1]:.2f}")
    rep.kv("core", f"{s['d_core'][0]:.2f} +- {s['d_core'][1]:.2f}")
    rep.kv("cell over core", f"{s['ratio'][0]:.2f} +- {s['ratio'][1]:.2f}")
    rep.line()
    rep.line("Water of the flux trap 10 % less dense")
    rep.kv("two-group model, Chapter 11", f"{s['ch11']:+.0f}", "", "pcm")
    rep.kv("  in dollars", s["ch11"] * 1e-5 / dollar(), "+.2f", "$")
    rep.kv("Monte Carlo, fresh fuel", f"{s['d_trap'][0]:+.0f} +- {s['d_trap'][1]:.0f}", "", "pcm")
    rep.save("companion/ch13/expected/l_secondway.txt")


if __name__ == "__main__":
    main()
