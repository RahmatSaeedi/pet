"""Chapter 11, model check: which cause makes how much of the difference
between the k of the 2D model and the published values.

One input is changed at a time and the core is solved again:
the mesh (limit of the mesh study), the guide plates of the control elements
(the base model has water in place of their aluminium), the burnup map
against one uniform burnup, the place of the trap (half a pitch off the
axis) and the graphite transfer constant. The two-group error itself comes
from the Monte Carlo calculation of the same core with fresh fuel
(research/ch11-montecarlo, l_transport.py).
Also printed: the dominance ratio k2/k1 of the core.
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np
import scipy.sparse.linalg as spla

from common import (R, axial, cell_ranges, cfe, core_map, eir_fuel, hrr_mesh,
                    hrr_solution, lattice_centre, model, reflector, xs)
from homayoun.report import Report
from targets import positions, thermal_factor
from we5_hrr_model import trap_ratios

S12_GRAPHITE = (2.216e-3, 7.0e-3, 1.2e-2, 2.216e-2)   # teaching ... printed value


def aluminium() -> model.Mat:
    """Two-group constants of solid aluminium from Chapter 6's data: no
    slowing down; the same D in both groups."""
    n = 0.060260                                  # 1e24 atoms/cm3 (Ch 9 cell)
    st = n * xs("Al-27", "sigma_s_free")
    sa = n * xs("Al-27", "sigma_a")
    return model.two_group("Al", 1 / (3 * st), 1 / (3 * (st + sa)), 0.0,
                           sa * thermal_factor(), 0.0)


def guide_fraction() -> float:
    """Aluminium share of the 6/23 of a control element outside its fuel
    plates: four plates (as thick as a fuel plate) in six plate pitches."""
    t = R("hrr.plate_thickness")
    t = float(t[0] if isinstance(t, (list, tuple)) else t)
    return 4 * t / (6 * (t + float(R("hrr.water_channel"))))


def cfe_with_plates(burnup: float) -> model.Mat:
    f_fuel, f_w = R("ch11.cfe_mix")
    fa = guide_fraction()
    return model.blend(f"cfe-al{burnup:g}", [
        (eir_fuel(burnup), f_fuel), (reflector("water"), f_w * (1 - fa)),
        (aluminium(), f_w * fa)])


def remake(mesh, fuel=None, control=None, graphite=None):
    """Copy of the mesh with the materials of one role made again."""
    out = []
    for m in mesh.mats:
        if m.name.startswith("fuel") and fuel:
            m = fuel(float(m.name[4:]))
        elif m.name.startswith("cfe") and control:
            m = control(float(m.name[3:]))
        elif m.name == "graphite" and graphite:
            m = graphite(m)
        out.append(m)
    return mesh.with_mats(mats=out)


def trap_off_axis(mesh):
    """The trap half a pitch off the axis: row 25 45 45 T 45 25."""
    t = mesh.tags
    cm = core_map()
    r = next(i for i, row in enumerate(cm) if "T" in row)
    cells = cell_ranges(cm, t["n"], t["nwx"], t["nwy"])
    js, left = cells[(r, 0)][0], cells[(r, 0)][1].start
    im, n = mesh.imat.copy(), t["n"]
    ids = {k: t["index"][k] for k in ("fuel25", "fuel45", "trap")}
    for c, k in enumerate(("fuel25", "fuel45", "fuel45", "trap", "fuel45", "fuel25")):
        im[js, left + c * n:left + (c + 1) * n] = ids[k]
    return mesh.with_mats(imat=im)


def mean_burnup() -> float:
    from common import token_burnup, token_width
    num = den = 0.0
    for row in core_map():
        for t in row:
            if t in "WGT":
                continue
            b, w = (R("ch11.cfe_burnup_pct"), 1.0) if t == "C" else (
                token_burnup(t), token_width(t))
            num, den = num + b * w, den + w
    return num / den


# [start: solve]
def solve():
    s = hrr_solution()
    mesh = s["mesh"]
    base = (s["k"], *trap_ratios(s))

    def case(m2, shift=None):
        q = model.solve(m2, adjoint_too=False)
        if shift:                                  # the trap has moved
            return (q["k"], shift(q), float("nan"))
        return (q["k"], *trap_ratios(q))

    def centre_off(q):
        f2 = model.group(q["phi"], mesh, 1)
        fuel = np.array([m.nsf[1] > 0 for m in mesh.mats])[q["mesh"].imat]
        x, y = positions(mesh)["P1"]
        from common import PITCH_X
        return model.interp(f2, mesh, x + PITCH_X / 2, y) / f2[fuel].mean()

    bu = mean_burnup()
    cases = [
        ("guide plates of aluminium put in", case(remake(mesh, control=cfe_with_plates))),
        (f"one burnup, {bu:.1f} %, for all fuel",
         case(remake(mesh, lambda b: eir_fuel(bu), lambda b: cfe(bu)))),
        ("trap half a pitch off the axis", case(trap_off_axis(mesh), centre_off))]
    return base, cases
# [end: solve]


def graphite_scan():
    """k and the two sites of the puzzle (P4 over P3: flux, importance,
    thermal worth) against the graphite transfer constant."""
    mesh = hrr_solution()["mesh"]
    rows = []
    for v in S12_GRAPHITE:
        g = lambda m, v=v: replace(m, s=((0.0, v), (0.0, 0.0)))
        q = model.solve(remake(mesh, graphite=g))
        pos = positions(mesh)
        (p3, a3), (p4, a4) = (model.values_at(q, *pos[p]) for p in ("P3", "P4"))
        f, a = p4[1] / p3[1], a4[1] / a3[1]
        rows.append((v, q["k"], f, a, f * a))
    return rows


def dominance():
    """Ratio of the second eigenvalue of the core to the first."""
    s = hrr_solution(6)
    lu = spla.splu(s["A"].tocsc())
    op = spla.LinearOperator(s["A"].shape, matvec=lambda v: lu.solve(s["F"] @ v))
    val = np.sort(np.abs(spla.eigs(op, k=3, which="LM", return_eigenvectors=False)))[::-1]
    return val[1] / val[0]


def main():
    base, cases = solve()
    r = Report()
    r.line("2D model, one input changed at a time (12 cells per pitch)")
    r.table(["case", "k", "k - base", "centre/fuel", "change %"],
            [["base model", base[0], "", base[1], ""]]
            + [[nm, c[0], f"{c[0] - base[0]:+.4f}", c[1],
                f"{100 * (c[1] / base[1] - 1):+.1f}"] for nm, c in cases],
            ["s", ".5f", "s", ".3f", "s"])
    r.kv("aluminium share of the non-fuel part of a CFE", guide_fraction(), ".3f", "", 48)
    r.line()
    r.line("Graphite transfer constant: k, and site P4 over site P3")
    r.table(["S12 1/cm", "k", "flux", "importance", "thermal worth"],
            [list(t) for t in graphite_scan()],
            [".3e", ".5f", ".3f", ".3f", ".3f"])
    r.kv("dominance ratio k2/k1 of the core", dominance(), ".3f", "", 48)
    r.save("companion/ch11/expected/l_causes.txt")


if __name__ == "__main__":
    main()
