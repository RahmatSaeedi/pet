"""Lesson d-coupled and WE 25-1: one answer for lutetium, or a named difference.

Chapter 18 (sec-ch18-f-trap) prints the Lu-176 capture rate in the trap and
Chapter 17 (sec-ch17-i-trap) the Lu-177 activity per mg of Lu-176 after 7 d
with its uncertainty. This program starts from Chapter 25's own case
(10 mg Lu at 60 % Lu-176, 7 d, trap, full four-node network) and removes ONE
difference at a time until it reaches Chapter 17's model, so that every step
of the gap has a name and a size.

Output: expected/l_lu_compare.txt
"""
from __future__ import annotations

import common as c
from common import Report, m, data
from homayoun.chapters import load


def m176_mg(sc: dict) -> float:
    """Mass (mg) of the Lu-176 atoms of the target at the start."""
    return c.lu_atoms(sc)["n176"] * m.molar("Lu-176") / c.NA * 1e3


# [start: solve]
def eob_activity(sc: dict, ingrowth: bool, branch: bool, flux: float = 1.0) -> float:
    """Lu-177 activity (Bq) at the end of the irradiation; every neutron rate
    of the scenario is multiplied by `flux`; branch=False sends every capture
    in Lu-176 to the ground state."""
    s = dict(sc)
    s["r176"], s["r175"], s["burn"] = (flux * sc["r176"], flux * sc["r175"],
                                       flux * sc["burn"])
    if not branch:
        s["bm"] = 0.0
    net = c.lu_network(s, with_ingrowth=ingrowth)
    at = c.lu_atoms(sc)
    n = net.history([at["n175"], at["n176"], 0.0, 0.0], [(sc["t_irr"], True)])
    return n[2] * sc["lam177"]
# [end: solve]


def solve() -> dict:
    sc = c.lu_direct()
    mg = m176_mg(sc)
    ch17 = load(17, "lessons_puzzle").chain()
    fac = ch17["fac"]
    steps = [
        ("Chapter 25 case (network)", eob_activity(sc, True, True)),
        ("without Lu-175 ingrowth", eob_activity(sc, False, True)),
        ("and every capture to the ground state", eob_activity(sc, False, False)),
        ("and Chapter 17's flux (x %.4f)" % fac, eob_activity(sc, False, False, fac)),
    ]
    rows = [(name, a / mg / 1e12) for name, a in steps]
    return dict(sc=sc, mg=mg, fac=fac, rows=rows, ch17=ch17["A"],
                ch17_rate=ch17["w"], ch17_burn=ch17["burn"])


def main():
    d = solve()
    r = Report()
    sc = d["sc"]
    r.line("Lu-176 capture rate in the trap (Chapters 18 and 25)")
    r.kv("Chapter 25 R176 (ANL flux, f = 23, g)", sc["r176"], ".5e", "1/s")
    r.kv("Chapter 17 omega (its mean flux)", d["ch17_rate"], ".5e", "1/s")
    r.kv("ratio Ch 17 / Ch 25", d["ch17_rate"] / sc["r176"], ".4f")
    r.kv("Chapter 17 flux factor on the ANL flux", d["fac"], ".4f")
    r.line()
    r.line("Lu-177 at the end of 7 d, TBq per mg of Lu-176 at the start")
    r.kv("mg of Lu-176 in the 10 mg target", d["mg"], ".4f", "mg")
    prev = None
    rows = []
    for name, a in d["rows"]:
        rows.append([name, a, 0.0 if prev is None else 100 * (a / prev - 1)])
        prev = a
    r.table(["step", "TBq/mg", "change %"], rows, ["s", ".4f", "+.2f"])
    r.kv("Chapter 17 best value", d["ch17"], ".4f", "TBq/mg")
    r.kv("last step / Chapter 17", d["rows"][-1][1] / d["ch17"], ".6f")
    r.kv("Chapter 25 case / Chapter 17", d["rows"][0][1] / d["ch17"], ".4f")
    r.line("change % = on the base of the line above")
    r.save("companion/ch25/expected/l_lu_compare.txt")


if __name__ == "__main__":
    main()
