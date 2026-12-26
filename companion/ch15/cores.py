"""Chapter 15: the 2D two-group HRR teaching model of Chapter 11 (A-200,
A-201, A-203) generalised to any core map, any set of inserted rods and a
target load in the trap. The materials, the solver and the perturbation
routines are Chapter 11's (loaded with homayoun.chapters.load), so a change
there propagates here on re-run.

Map tokens (as ch11.core_map): a number = standard element at that burnup
(%), C = control element (burnup ch11.cfe_burnup_pct; "C0" = control
element at 0 %), T = water trap,
G = graphite, W = water. Rows from the top, columns from the left. A token
that ends in "h" is half a pitch wide (beside the trap of the benchmark).
"""
from __future__ import annotations

import functools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402

c11 = load(11, "common")
m11 = load(11, "model")
R = data.reg

PLATES_SFE = R("hrr.plates_standard")
PLATES_CFE = R("hrr.plates_control")


def benchmark_map() -> tuple:
    return tuple(R("ch11.core_map"))


def split(cmap) -> list[list[str]]:
    return [row.split() for row in cmap]


@functools.lru_cache(maxsize=None)
def build(cmap: tuple, rods: frozenset = frozenset(), trap_load: float = 0.0,
          per_pitch: int | None = None, rod_dsa: tuple | None = None,
          shift: float = 0.0):
    """Mesh for a core map. rods: (row, col) positions of control elements
    with the rod in. trap_load: thermal absorption added to the trap
    (1/cm, smeared over the trap position, A-283). shift: burnup points
    (%) added to every element (a later state of the same loading). Returns the mesh with
    tags: index (material ids), pos (cell-index arrays per map position)."""
    n = per_pitch or int(R("ch11.mesh_per_pitch"))
    cm = split(cmap)
    nrow, ncol = len(cm), int(round(sum(c11.token_width(t) for t in cm[0])))
    wx = R("hrr.water_reflector_x_mm") / 10.0
    wy = R("hrr.water_reflector_y_mm") / 10.0
    nwx = int(round(wx / c11.PITCH_X))
    nwy = int(round(wy / c11.PITCH_Y))
    mats, index = [], {}

    def mid(key, factory):
        if key not in index:
            index[key] = len(mats)
            mats.append(factory())
        return index[key]

    water = mid("water", lambda: c11.reflector("water"))
    cfe_bu = R("ch11.cfe_burnup_pct") + shift
    total_rows, total_cols = nrow + 2 * nwy, ncol + 2 * nwx
    imat = np.full((total_rows * n, total_cols * n), water, int)
    where = c11.cell_ranges(cm, n, nwx, nwy)
    for r, row in enumerate(cm):
        for c, tok in enumerate(row):
            here = where[(r, c)]
            if tok == "W":
                imat[here] = mid("corner", lambda: c11.reflector("water"))
            elif tok == "G":
                imat[here] = mid("graphite", lambda: c11.reflector("graphite"))
            elif tok == "T":
                def trap():
                    w = c11.reflector("water")
                    return m11.add_absorption(w, (0.0, trap_load), "trap")
                imat[here] = mid("trap", trap)
            elif tok.startswith("C"):
                rod = (r, c) in rods
                bu = cfe_bu if tok == "C" else float(tok[1:]) + shift
                imat[here] = mid(f"cfe{(r, c)}",
                                lambda rod=rod, bu=bu: c11.cfe(bu, rod, rod_dsa))
            else:
                bu = c11.token_burnup(tok) + shift
                imat[here] = mid(f"fuel{bu:g}", lambda bu=bu: c11.eir_fuel(bu))
    dx = np.full(total_cols * n, c11.PITCH_X / n)
    dy = np.full(total_rows * n, c11.PITCH_Y / n)
    H, delta = c11.axial()
    mesh = m11.Mesh(dx, dy, imat, mats, ("zero",) * 4, bz2=m11.axial_bz2(H, delta),
                    x0=-(nwx + ncol / 2) * c11.PITCH_X, y0=-(nwy + nrow / 2) * c11.PITCH_Y)
    idx = np.arange(mesh.n).reshape(mesh.ny, mesh.nx)
    pos = {rc: idx[cells].ravel() for rc, cells in where.items()}
    mesh.tags.update(index=index, pos=pos, n=n, cmap=cmap, tokens=cm)
    return mesh


@functools.lru_cache(maxsize=None)
def solve(cmap: tuple, rods: frozenset = frozenset(), trap_load: float = 0.0,
          per_pitch: int | None = None, adjoint: bool = False,
          shift: float = 0.0):
    return m11.solve(build(cmap, rods, trap_load, per_pitch, None, shift), adjoint)


def control_positions(cmap) -> list[tuple[int, int]]:
    return [(r, c) for r, row in enumerate(split(cmap)) for c, t in enumerate(row)
            if t.startswith("C")]


def fuel_positions(cmap) -> list[tuple[int, int]]:
    return [(r, c) for r, row in enumerate(split(cmap)) for c, t in enumerate(row)
            if t not in "WGT"]


def cell_power(sol) -> np.ndarray:
    """Fission rate per cell (relative): sum_g Sigma_f,g phi_g V."""
    mesh = sol["mesh"]
    n = mesh.n
    V = mesh.volumes()
    sf = [np.array([mesh.mats[k].sf[g] for k in mesh.imat.ravel()]) for g in range(2)]
    return sum(sf[g] * sol["phi"][g * n:(g + 1) * n] for g in range(2)) * V


def element_table(sol) -> dict:
    """Per fuel position: plates, power share, radial factor per plate
    (element power per plate / core power per plate), local factor (largest
    cell power density / element mean, homogenised element)."""
    mesh = sol["mesh"]
    p = cell_power(sol)
    V = mesh.volumes()
    cm = mesh.tags["tokens"]
    out = {}
    total = 0.0
    plates_total = 0
    for rc in fuel_positions(mesh.tags["cmap"]):
        cells = mesh.tags["pos"][rc]
        tok = cm[rc[0]][rc[1]]
        plates = (PLATES_CFE if tok.startswith("C") else PLATES_SFE) * c11.token_width(tok)
        pe = p[cells].sum()
        dens = p[cells] / V[cells]
        out[rc] = {"plates": plates, "power": pe, "local": dens.max() / dens.mean(),
                   "token": cm[rc[0]][rc[1]]}
        total += pe
        plates_total += plates
    for rc, e in out.items():
        e["share"] = e["power"] / total
        e["radial"] = (e["power"] / e["plates"]) / (total / plates_total)
        e["rl"] = e["radial"] * e["local"]
    return out


def flux_scale(sol, power_w: float | None = None) -> float:
    """Factor from the 2D shape to MIDPLANE flux (n/cm2/s) at the given
    power (default the benchmark power) with the chopped-cosine axial shape
    (as Ch 11 WE 11-5)."""
    mesh = sol["mesh"]
    H, delta = c11.axial()
    fis = cell_power(sol).sum()
    cbar = m11.axial_mean(H, delta)
    P = (R("hrr.power") * 1e6) if power_w is None else power_w
    return P * R("hrr.fissions_per_joule") / (fis * H * cbar)


def trap_flux(sol, power_w: float | None = None) -> float:
    """Axial-average thermal (group-2) flux averaged over the trap position."""
    mesh = sol["mesh"]
    H, delta = c11.axial()
    cbar = m11.axial_mean(H, delta)
    rc = [(r, c) for r, row in enumerate(mesh.tags["tokens"])
          for c, t in enumerate(row) if t == "T"][0]
    cells = mesh.tags["pos"][rc]
    phi2 = sol["phi"][mesh.n:][cells]
    return float(phi2.mean() * flux_scale(sol, power_w) * cbar)


def core_thermal_flux(sol, power_w: float | None = None) -> float:
    """Axial-average thermal flux averaged over all fuel positions."""
    mesh = sol["mesh"]
    H, delta = c11.axial()
    cbar = m11.axial_mean(H, delta)
    cells = np.concatenate([mesh.tags["pos"][rc] for rc in fuel_positions(mesh.tags["cmap"])])
    V = mesh.volumes()[cells]
    phi2 = sol["phi"][mesh.n:][cells]
    return float((phi2 * V).sum() / V.sum() * flux_scale(sol, power_w) * cbar)


def worth(cmap: tuple, rods, trap_load: float = 0.0) -> float:
    """Exact reactivity of inserting the rods (re-solved): 1/k0 - 1/k."""
    k0 = solve(cmap, frozenset(), trap_load)["k"]
    k1 = solve(cmap, frozenset(rods), trap_load)["k"]
    return 1.0 / k0 - 1.0 / k1


def u235_grams(cmap) -> float:
    """U-235 mass in the core (g) from the element burnups (burnup = % of
    the fresh U-235 atoms lost; CFE carry 17/23 of an SFE)."""
    g0 = R("hrr.u235_per_standard")
    cfe_bu = R("ch11.cfe_burnup_pct")
    tot = 0.0
    for r, row in enumerate(split(cmap)):
        for t in row:
            if t.startswith("C"):
                bu = cfe_bu if t == "C" else float(t[1:])
                tot += g0 * PLATES_CFE / PLATES_SFE * (1 - bu / 100)
            elif t not in "WGT":
                tot += g0 * c11.token_width(t) * (1 - c11.token_burnup(t) / 100)
    return tot
