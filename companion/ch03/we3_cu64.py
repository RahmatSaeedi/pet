"""WE 3-3 (A): Cu-64 decay branches and why both reactor and cyclotron
routes exist: decay energies on both sides of the A = 64 valley, partial
half-lives, and the Q-value, target abundance and product chemistry of
the four routes.

Output: expected/we3_cu64.txt
"""
from __future__ import annotations

import common
from common import data, model, Report, R, write_csv

ROUTES = [("reactor, thermal", R("Cu-63", "n", ["g"], "Cu-64")),
          ("reactor, fast", R("Zn-64", "n", ["p"], "Cu-64")),
          ("cyclotron", R("Ni-64", "p", ["n"], "Cu-64")),
          ("cyclotron", R("Ni-64", "d", ["n", "n"], "Cu-64"))]
TRS473 = dict(zip(("EC", "B+", "B-"),             # tag (b), Hermanne 2021
                  data.reg("nuclear_models.cu64_branches_trs473_pct")))


# [start: solve]
def branches():
    """(mode, fraction, Q keV, partial half-life h) for Cu-64."""
    t = data.half_life("Cu-64", "h")
    q = {"EC": model.q_ec("Cu-64", "Ni-64"),
         "B+": model.q_beta_plus("Cu-64", "Ni-64"),
         "B-": model.q_beta_minus("Cu-64", "Zn-64")}
    out = []
    for mode in ("EC", "B+", "B-"):
        b = data.branch("Cu-64", mode)
        out.append((mode, b, q[mode] * 1000,
                    model.partial_half_life(t, b)))
    return t, out


def route_rows():
    rows = []
    for kind, rx in ROUTES:
        same = rx.target.split("-")[0] == rx.product.split("-")[0]
        rows.append([kind, rx.label(), rx.q(),
                     model.reaction_threshold(rx),
                     data.abundance(rx.target),
                     "same (carrier)" if same else "different"])
    return rows
# [end: solve]


def main() -> None:
    t, br = branches()
    r = Report()
    r.kv("Cu-64 half-life (ENSDF)", t, ".4f", "h")
    r.line()
    r.table(["mode", "fraction", "Q keV", "partial T1/2 h"],
            [list(x) for x in br], ["s", ".4f", ".2f", ".2f"])
    tot = sum(x[1] for x in br)
    r.kv("sum of fractions", tot, ".4f")
    ec, bp = br[0][1], br[1][1]
    r.kv("beta+/EC ratio", bp / ec, ".3f")
    r.kv("511 keV photons per decay (2 x beta+)", 2 * bp, ".3f")
    r.line()
    r.line("Same branches in the older TRS-473 evaluation (Hermanne 2021)")
    r.table(["mode", "ENSDF %", "TRS-473 %", "diff %-points"],
            [[m, b * 100, TRS473[m], b * 100 - TRS473[m]]
             for m, b, _, _ in br], ["s", ".2f", ".1f", "+.2f"])
    r.line()
    r.line("Routes to Cu-64")
    r.table(["route", "reaction", "Q MeV", "T_th", "theta", "element"],
            route_rows(), ["s", "s", "+.3f", ".3f", ".4f", "s"])
    r.save("companion/ch03/expected/we3_cu64.txt")
    # figure ch03-branches: activity of each branch from 1 MBq at t = 0
    th = data.half_life("Cu-64", "h")
    rows = []
    for k in range(0, 49):
        t = float(k)
        f = model.decay_factor(t, th)
        rows.append([t, f] + [data.branch("Cu-64", m) * f
                              for m in ("EC", "B+", "B-")])
    write_csv("diagrams/data/ch03-branches.csv",
              ["t", "total", "ec", "bp", "bm"], rows)


if __name__ == "__main__":
    main()
