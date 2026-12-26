"""WE 3-7 (A): neutron-rich vs proton-rich, made quantitative. For every
stable nuclide of the chart strip around A = 64, where do (n,g), (n,p),
(p,n) and (d,n) put the product, and can the product emit positrons
(Q_EC > 2 m_e c^2)?

Output: expected/we7_sides.txt
"""
from __future__ import annotations

from collections import Counter

import common
from common import data, model, Report
import stability

SHIFT = {"(n,g)": (0, 1), "(n,p)": (-1, 1), "(p,n)": (1, -1),
         "(d,n)": (1, 0), "(p,a)": (-1, -2), "(n,a)": (-2, -1)}


# [start: solve]
def product_of(z: int, a: int, channel: str) -> tuple[int, int]:
    dz, dn = SHIFT[channel]
    return z + dz, a + dz + dn


def positron_possible(z: int, a: int) -> bool:
    """Q_EC to the Z-1 isobar larger than 2 m_e c^2."""
    me = data.nuclear()["mass_excess"]
    down = model.name_of(z - 1, a)
    if down not in me:
        return False
    return model.q_ec(model.name_of(z, a), down) > 2 * model.ME


def survey(channel: str) -> tuple[Counter, int, int]:
    """Sides of the products made from the stable nuclides of the strip;
    also how many of them can emit positrons."""
    me = data.nuclear()["mass_excess"]
    sides, n_pos, n = Counter(), 0, 0
    for z, nn, a, side in stability.chart_strip(26, 32, 54, 70):
        if side != "stable":
            continue
        zp, ap = product_of(z, a, channel)
        if model.name_of(zp, ap) not in me:
            continue
        n += 1
        sides[model.beta_side(zp, ap)] += 1
        n_pos += positron_possible(zp, ap)
    return sides, n_pos, n
# [end: solve]


def main() -> None:
    r = Report()
    r.line("Products of six channels on the stable nuclides Z 26..32,")
    r.line("A 54..70 (sides from AME2020 masses)")
    r.line()
    rows = []
    for ch in SHIFT:
        s, npos, n = survey(ch)
        rows.append([ch, n, s["beta-"], s["both"], s["EC/beta+"],
                     s["stable"], npos])
    r.table(["channel", "targets", "beta-", "both", "EC/b+", "stable",
             "e+ allowed"], rows, ["s", "d", "d", "d", "d", "d", "d"])
    r.line()
    r.line("Campus examples: decay energies of the product (keV)")
    ex = [("Cu-63", "(n,g)"), ("Zn-64", "(n,p)"), ("Ni-64", "(p,n)"),
          ("Mo-98", "(n,g)"), ("Lu-176", "(n,g)"), ("Te-130", "(n,g)"),
          ("O-18", "(p,n)"), ("Zn-68", "(p,n)"), ("Y-89", "(p,n)")]
    me = data.nuclear()["mass_excess"]
    rows = []
    for tgt, ch in ex:
        z, a = model.za(tgt)
        zp, ap = product_of(z, a, ch)
        prod = model.name_of(zp, ap)
        up, down = model.name_of(zp + 1, ap), model.name_of(zp - 1, ap)
        qm = model.q_beta_minus(prod, up) * 1000 if up in me else None
        qe = model.q_ec(prod, down) * 1000 if down in me else None
        rows.append([f"{tgt}{ch}", prod,
                     f"{qm:.1f}" if qm is not None else "-",
                     f"{qe:.1f}" if qe is not None else "-",
                     model.beta_side(zp, ap)])
    r.table(["reaction", "product", "Q_b- keV", "Q_EC keV", "side"], rows,
            ["s", "s", "s", "s", "s"])
    r.save("companion/ch03/expected/we7_sides.txt")


if __name__ == "__main__":
    main()
