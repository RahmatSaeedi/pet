"""Lesson 11-g (sensitivity): sensitivity coefficients of k to the group
constants of the HRR model, S = (dk/k)/(dp/p), from first-order
perturbation (one forward and one adjoint solution for all of them) and
from re-solving with each constant changed by +1 %.

Fuel constants are changed in every fuel material (all burnups, standard
and control elements); water and graphite constants in every region of
that material (trap, corners and reflector).
"""
from __future__ import annotations

from dataclasses import replace

from common import model, hrr_solution
from homayoun.report import Report

STEP = 0.01
CASES = [("fuel", "sa", 0), ("fuel", "sa", 1), ("fuel", "nsf", 0),
         ("fuel", "nsf", 1), ("fuel", "s", 0), ("fuel", "D", 0),
         ("fuel", "D", 1), ("water", "sa", 1), ("water", "s", 0),
         ("water", "D", 1), ("graphite", "s", 0), ("graphite", "D", 1)]


def scaled(m, attr, g, f):
    if attr == "s":                       # fast-to-thermal transfer
        s = ((m.s[0][0], m.s[0][1] * f), m.s[1])
        return replace(m, s=s)
    vals = list(getattr(m, attr))
    vals[g] *= f
    out = replace(m, **{attr: tuple(vals)})
    if attr == "nsf":                     # keep sigma_f consistent
        sf = list(m.sf)
        sf[g] *= f
        out = replace(out, sf=tuple(sf))
    return out


def owner(m) -> str:
    if m.name.startswith(("fuel", "cfe")):
        return "fuel"
    return "graphite" if m.name == "graphite" else "water"


# [start: solve]
def solve():
    s = hrr_solution()
    mesh = s["mesh"]
    rows = []
    for mat, attr, g in CASES:
        mats = [scaled(m, attr, g, 1 + STEP) if owner(m) == mat else m
                for m in mesh.mats]
        p = model.perturb(s, mesh.with_mats(mats=mats))
        s_first = p["first"] * s["k"] / STEP
        s_exact = (p["k2"] - s["k"]) / s["k"] / STEP
        name = {"sa": "Sa", "nsf": "nuSf", "s": "S12", "D": "D"}[attr]
        label = f"{mat} {name}" + ("" if attr == "s" else str(g + 1))
        rows.append((label, s_first, s_exact))
    return s["k"], rows
# [end: solve]


def main():
    k, rows = solve()
    r = Report()
    r.kv("k of the model", k, ".5f")
    r.line(f"Sensitivity coefficients S = (dk/k)/(dp/p), step {100 * STEP:g} %:")
    r.table(["constant", "first order", "exact"], [list(t) for t in rows],
            ["s", "+.4f", "+.4f"])
    r.save("companion/ch11/expected/l_sensitivity.txt")


if __name__ == "__main__":
    main()
