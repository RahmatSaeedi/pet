"""Lesson 11-e (another adjoint): which fuel elements an ex-core detector
sees.

A small thermal detector at P5 (A-213). The adjoint of the source problem
WITHOUT fission, L^T psi = Sigma_d, gives psi_g(r): the probability-like
importance of a group-g neutron at r for reaching the detector directly.
The detector signal from the fission neutrons born in element e is then
R_e = sum over e of psi_1 (F phi)_1; the fractions R_e / R are the
spatial weighting of the detector over the core (eq-ch11-reciprocity).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse.linalg as spla

from common import (R, model, hrr_solution, core_map, lattice_centre, token_width,
                    patch_cells, PITCH_X, PITCH_Y)
from homayoun.report import Report
from targets import positions


# [start: solve]
def solve():
    s = hrr_solution()
    mesh = s["mesh"]
    n = mesh.n
    det = np.zeros(2 * n)
    # the detector fills a square of one third of a pitch around its place
    ii, jj = patch_cells(mesh, positions(mesh)[R("ch11.detector_position")])
    for j in jj:
        det[n + j * mesh.nx + ii] = 1.0
    psi = spla.spsolve(s["A"].T.tocsc(), det)
    src = (s["F"] @ s["phi"])[:n]                 # fission neutrons, group 1
    contrib = psi[:n] * src
    xc, yc = np.meshgrid(mesh.xc(), mesh.yc())
    xc, yc = xc.ravel(), yc.ravel()
    rows = []
    for r, row in enumerate(core_map()):
        for c, tok in enumerate(row):
            if tok in "WGT":
                continue
            x0, y0 = lattice_centre(mesh, r, c)
            sel = ((np.abs(xc - x0) < token_width(tok) * PITCH_X / 2)
                   & (np.abs(yc - y0) < PITCH_Y / 2))
            rows.append((f"r{r} c{c}", tok, contrib[sel].sum(),
                         src[sel].sum()))
    tot = sum(t[2] for t in rows)
    stot = sum(t[3] for t in rows)
    rows = sorted([(e, t, w / tot, q / stot) for e, t, w, q in rows],
                  key=lambda t: -t[2])
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Share of the detector signal (direct, no multiplication) and of")
    r.line("the fission source, by fuel element (map row, column):")
    r.table(["element", "burnup", "signal share", "source share"],
            [list(t) for t in rows[:8]], ["s", "s", ".3f", ".3f"])
    cum = np.cumsum([t[2] for t in rows])
    r.line()
    r.kv("elements in the core (two halves = 1)",
         sum(token_width(t[1]) for t in rows), ".0f", "", 42)
    r.kv("signal share of the 3 nearest", cum[2], ".3f")
    r.kv("signal share of the 6 nearest", cum[5], ".3f")
    r.kv("elements for 90 % of the signal", int(np.searchsorted(cum, 0.9) + 1), "d")
    r.save("companion/ch11/expected/l_detector.txt")


if __name__ == "__main__":
    main()
