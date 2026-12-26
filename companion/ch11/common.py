"""Chapter 11 shared inputs: register keys in one place, the materials and
the 2D two-group HRR teaching model (x-y, axial buckling)."""
from __future__ import annotations

import functools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
import model  # noqa: E402  (companion/ch11/model.py)

R = data.reg


def nu_bar() -> float:
    """Mean neutrons per thermal fission of U-235 (Ch 6 data, ENDF/B-VIII.0)."""
    return float(data.nuclear()["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]["value"])


def xs(nuclide: str, key: str) -> float:
    """Thermal-data value of a nuclide from the Ch 6 overlay (barns or -)."""
    return float(data.nuclear()["neutron_xs"]["nuclides"][nuclide][key]["value"])


def xs_element(el: str) -> float:
    return float(data.nuclear()["neutron_xs"]["elements"][el]["sigma_a"])


# ------------------------------------------------------------------ materials

def eir_fuel(burnup_pct: float) -> model.Mat:
    """EIR two-group constants of the LEU standard cell (Ch 10 register,
    TECDOC-233 F-3 Table 4), linearly interpolated in burnup (A-200)."""
    bus = R("hrr_xs2g.burnups_pct")
    keys = ["fuel_leu_bu0", "fuel_leu_bu5", "fuel_leu_bu10", "fuel_leu_bu29", "fuel_leu_bu48"]
    rows = np.array([R("hrr_xs2g." + k) for k in keys], float)
    c = [float(np.interp(burnup_pct, bus, rows[:, j])) for j in range(7)]
    D1, D2, sa1, sa2, nsf1, nsf2, s12 = c
    nu = nu_bar()
    return model.two_group(f"fuel{burnup_pct:g}", D1, D2, sa1, sa2, s12,
                           nsf1, nsf2, nsf1 / nu, nsf2 / nu)


def reflector(name: str) -> model.Mat:
    """EIR two-group constants of water or graphite (Ch 10 register). For
    graphite the fast-to-thermal transfer is Ch 10's corrected teaching
    value 2.216e-3 1/cm (A-189, D-103; the published 2.216e-2 is judged an
    exponent misprint)."""
    D1, D2, sa1, sa2, s12 = R("hrr_xs2g." + name)
    if name == "graphite":
        s12 = R("ch10.graphite_s12_corrected")
    return model.two_group(name, D1, D2, sa1, sa2, s12)


def cfe(burnup_pct: float, rod: bool = False, rod_dsa=None) -> model.Mat:
    """Control fuel element: 17/23 standard cell + 6/23 water (A-200);
    with the rod in, the homogenised absorber increment A-203 is added."""
    f_fuel, f_w = R("ch11.cfe_mix")
    m = model.blend(f"cfe{burnup_pct:g}", [(eir_fuel(burnup_pct), f_fuel),
                                            (reflector("water"), f_w)])
    if rod:
        dsa = R("ch11.rod_dsa") if rod_dsa is None else rod_dsa
        m = model.add_absorption(m, tuple(dsa), name=m.name + "rod")
    return m


# ------------------------------------------------------------------ HRR model

PITCH_X = 8.1     # cm, lattice pitch along x (Ch 10 reading of TECDOC-233 Fig. 1)
PITCH_Y = 7.7     # cm, along y (graphite rows are the y faces)


def core_map() -> list[list[str]]:
    """Tokens of the map, row by row. A token that ends in "h" is half a
    pitch wide: the benchmark has the trap on both symmetry axes, with half
    an element on each side of it (TECDOC-233 p. 445, quarter core)."""
    return [row.split() for row in R("ch11.core_map")]


def token_width(tok: str) -> float:
    """Width of a map token in lattice pitches (1, or 0.5 for "...h")."""
    return 0.5 if tok.endswith("h") else 1.0


def token_burnup(tok: str) -> float:
    """Burnup (%) of a fuel token such as "45" or "45h"."""
    return float(tok.rstrip("h"))


def span(row: list[str], col: int) -> tuple[float, float]:
    """(start, width) of a token of one map row, in pitches from the left."""
    return sum(token_width(t) for t in row[:col]), token_width(row[col])


def cell_ranges(cmap, n: int, nwx: int, nwy: int) -> dict:
    """{(row, col): (slice of y cells, slice of x cells)} of every map
    position, for n mesh cells per pitch (n even: half-pitch tokens)."""
    assert n % 2 == 0, "the map has half-pitch positions: use an even mesh"
    nrow = len(cmap)
    out = {}
    for r, row in enumerate(cmap):
        j = (nrow + 2 * nwy - 1 - (nwy + r)) * n
        for c in range(len(row)):
            a, w = span(row, c)
            i = nwx * n + int(round(a * n))
            out[(r, c)] = (slice(j, j + n), slice(i, i + int(round(w * n))))
    return out


def axial():
    """(H, delta) in cm: active height and axial extrapolation (benchmark)."""
    return R("hrr.active_height") / 10.0, R("hrr.axial_reflector_savings_cm")


@functools.lru_cache(maxsize=None)
def hrr_mesh(per_pitch: int | None = None, rods: bool = False, rod_dsa=None,
             trap: str = "water") -> model.Mesh:
    """2D x-y two-group HRR teaching model (A-200): the 6 x 5 grid with its
    graphite rows, three element widths of water beyond (to zero flux),
    BOL burnup map, axial leakage D B_z^2 (H = 60 cm + 2 x 8 cm).
    Materials get their own index per role so that a perturbation can
    change one role only ('trap' is water in the base case)."""
    n = per_pitch or int(R("ch11.mesh_per_pitch"))
    cmap = core_map()
    wx = R("hrr.water_reflector_x_mm") / 10.0
    wy = R("hrr.water_reflector_y_mm") / 10.0
    ncol = int(round(sum(token_width(t) for t in cmap[0])))
    nrow = len(cmap)
    nwx = int(round(wx / PITCH_X))
    nwy = int(round(wy / PITCH_Y))
    # material table
    mats, index = [], {}

    def mid(key, factory):
        if key not in index:
            index[key] = len(mats)
            mats.append(factory())
        return index[key]

    water = mid("water", lambda: reflector("water"))
    trap_id = mid("trap", lambda: _trap_material(trap))
    cfe_bu = R("ch11.cfe_burnup_pct")
    # lattice-cell material ids (rows of the map from the top; y grows upward)
    total_rows = nrow + 2 * nwy
    total_cols = ncol + 2 * nwx
    imat = np.full((total_rows * n, total_cols * n), water, int)
    for (r, c), cells in cell_ranges(cmap, n, nwx, nwy).items():
        tok = cmap[r][c]
        if tok == "W":
            imat[cells] = mid("corner", lambda: reflector("water"))
        elif tok == "G":
            imat[cells] = mid("graphite", lambda: reflector("graphite"))
        elif tok == "T":
            imat[cells] = trap_id
        elif tok == "C":
            key = f"cfe{(r, c)}"
            imat[cells] = mid(key, lambda: cfe(cfe_bu, rods, rod_dsa))
        else:
            bu = token_burnup(tok)
            imat[cells] = mid(f"fuel{bu:g}", lambda bu=bu: eir_fuel(bu))
    dx = np.full(total_cols * n, PITCH_X / n)
    dy = np.full(total_rows * n, PITCH_Y / n)
    H, delta = axial()
    mesh = model.Mesh(dx, dy, imat, mats, ("zero", "zero", "zero", "zero"),
                      bz2=model.axial_bz2(H, delta),
                      x0=-(nwx + ncol / 2) * PITCH_X, y0=-(nwy + nrow / 2) * PITCH_Y)
    mesh.tags.update(index=index, nwx=nwx, nwy=nwy, ncol=ncol, nrow=nrow, n=n)
    return mesh


def _trap_material(kind: str) -> model.Mat:
    if kind == "water":
        return reflector("water")
    raise ValueError(kind)


def lattice_centre(mesh: model.Mesh, row: int, col: int) -> tuple[float, float]:
    """(x, y) of the centre of a map position (row from the top of the
    map, col from the left)."""
    t = mesh.tags
    a, w = span(core_map()[row], col)
    x = mesh.x0 + (t["nwx"] + a + w / 2) * PITCH_X
    y = mesh.y0 + (t["nwy"] + (t["nrow"] - 1 - row) + 0.5) * PITCH_Y
    return x, y


def patch_cells(mesh: model.Mesh, xy: tuple[float, float]) -> tuple:
    """(column indices, row indices) of the mesh cells in the square of one
    third of a pitch around a point: where a small sample is smeared. The
    size is fixed in cm, so the result does not depend on the mesh."""
    m = max(1, mesh.tags["n"] // 3)
    x, y = xy
    ii = np.sort(np.argsort(np.abs(mesh.xc() - x), kind="stable")[:m])
    jj = np.sort(np.argsort(np.abs(mesh.yc() - y), kind="stable")[:m])
    return ii, jj


def find(token: str) -> list[tuple[int, int]]:
    return [(r, c) for r, row in enumerate(core_map()) for c, t in enumerate(row) if t == token]


@functools.lru_cache(maxsize=None)
def hrr_solution(per_pitch: int | None = None):
    return model.solve(hrr_mesh(per_pitch))


def fuel_mask(mesh: model.Mesh) -> np.ndarray:
    """Cells that contain fuel (nsf > 0)."""
    return np.array([mesh.mats[k].nsf[1] > 0 for k in mesh.imat.ravel()])
