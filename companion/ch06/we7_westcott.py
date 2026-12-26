"""WE 6-7 (N): Westcott g(T) from resonance parameters for Lu-176, Cd-113,
In-115 and Au-197; comparison with the evaluated g at 293.6 K; effect of
the pool temperature on the thermal Lu-177 production rate."""
from __future__ import annotations

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv

NUC = ["Lu-176", "Cd-113", "In-115", "Au-197"]
T_SCAN = [293.6, 311.15, 333.15, 373.15, 473.15, 573.15]


# [start: solve]
def g_of(nuc, t_k):
    r = inp.resonances(nuc)
    return m.westcott_g_resonances(r["rows"], r["awr"], r["spin"], t_k)


def solve():
    table = []
    for n in NUC:
        e = inp.xs_entry(n, "g_g")
        table.append((n, g_of(n, 293.6), float(e["value"]),
                      e.get("endf71", float("nan")),
                      [g_of(n, t) for t in T_SCAN]))
    # Lu-176 thermal rate per unit conventional flux: g(T) sigma0 at fixed n v0
    t20, t60 = 293.15, 333.15
    g20, g60 = g_of("Lu-176", t20), g_of("Lu-176", t60)
    return table, (g20, g60, g60 / g20 - 1.0)
# [end: solve]


def main():
    table, (g20, g60, rel) = solve()
    r = Report()
    r.line("Westcott g at 293.6 K: rebuilt from ENDF/B-VIII.0 levels vs data")
    r.table(["nuclide", "rebuilt", "data file", "ENDF/B-VII.1"],
            [[n, a, b, c] for n, a, b, c, _ in table], ["s", ".4f", ".4f", ".4f"])
    r.line()
    r.line("g(T) rebuilt (T in K)")
    r.table(["nuclide"] + [f"{t:.0f}" for t in T_SCAN],
            [[n] + s for n, _, _, _, s in table], ["s"] + [".4f"] * len(T_SCAN))
    r.line()
    r.kv("Lu-176 g at 20 C", g20, ".4f")
    r.kv("Lu-176 g at 60 C", g60, ".4f")
    r.kv("rate at equal n, 20 -> 60 C", 100 * rel, "+.2f", "%")
    r.save("companion/ch06/expected/we7_westcott.txt")
    write_csv("diagrams/data/ch06-westcott.csv", ["T"] + [n.replace("-", "").lower()
                                                         for n in NUC],
              [[t] + [x[4][i] for x in table] for i, t in enumerate(T_SCAN)], ".5g")


if __name__ == "__main__":
    main()
