"""WE 3-14 (A): two routes to Ga-68. The generator parent Ge-68 from
Ga-69(p,2n), and the direct route Zn-68(p,n): Q-values, thresholds, the
decay of parent and product, and how fast each nuclide approaches its
saturation activity during an irradiation (growth law of the chapter).

Output: expected/we15_ga68.txt
"""
from __future__ import annotations

import common  # noqa: F401
from common import data, model, Report, R

ROUTES = [R("Ga-69", "p", ["n", "n"], "Ge-68"), R("Zn-68", "p", ["n"], "Ga-68")]


# [start: solve]
def saturation_table(nuc: str, hours: list[float]) -> list[float]:
    """Saturation factor 1 - exp(-lambda t) for irradiations of t hours."""
    th = data.half_life(nuc, "h")
    return [model.saturation_factor(t, th) for t in hours]
# [end: solve]


def main() -> None:
    r = Report()
    r.line("Two routes to Ga-68")
    rows = []
    for rx in ROUTES:
        try:
            ab = data.abundance(rx.target)
        except KeyError:                  # not in the data files
            ab = "-"
        rows.append([rx.label(), rx.q(), model.reaction_threshold(rx), ab])
    r.table(["reaction", "Q MeV", "T_th MeV", "target abund."], rows,
            ["s", "+.4f", ".3f", ".4f"])
    r.line()
    r.kv("Q_EC Ge-68 -> Ga-68", model.q_ec("Ge-68", "Ga-68") * 1000, ".1f",
         "keV")
    r.kv("Q_EC Ga-68 -> Zn-68", model.q_ec("Ga-68", "Zn-68") * 1000, ".1f",
         "keV")
    r.kv("half-life Ge-68", data.half_life("Ge-68", "d"), ".2f", "d")
    r.kv("half-life Ga-68", data.half_life("Ga-68", "min"), ".2f", "min")
    r.line()
    hours = [1.0, 24.0, 720.0]
    r.line("Saturation factor after an irradiation of t hours")
    r.table(["nuclide", "1 h", "24 h", "720 h"],
            [[n] + saturation_table(n, hours) for n in ("Ge-68", "Ga-68")],
            ["s", ".3e", ".3e", ".3e"])
    r.save("companion/ch03/expected/we15_ga68.txt")


if __name__ == "__main__":
    main()
