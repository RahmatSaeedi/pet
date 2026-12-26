"""Scattered photons behind the lead wall of the cell (Chapter 57, lesson d-wall).

The line sum of l_d.py counts only photons that crossed the wall without any
collision.  This program adds the photons that were scattered in the wall and
still reached the person: Chapter 33's point_through() (point source in front of
the wall, point detector behind it, every collision sends its expected share to
the detector), run once for every important line and every thickness of a grid.
Physics list of Chapter 33: Klein-Nishina on free electrons, photoelectric
absorbed on the spot; NO coherent scattering, fluorescence or bremsstrahlung.
Distances: source to inner face and source to person are those of the lessons.
Slow (minutes); the result is kept in expected/wall_mc.json and read by name.
"""
import json
import math
import os

import common as c
from homayoun.chapters import load
from homayoun.report import ROOT, Report

ML = load(33, "model_layers")
JS = os.path.join(ROOT, "companion", "ch57", "expected", "wall_mc.json")
S_CM = 100.0 * c.PUZ["source_to_inner_face_m"]     # source to the inner face of the wall
D_CM = 100.0 * c.D_OP
GRID = [5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 50.0, 60.0]     # mm of lead
LINES = {"I-131": [0.2843, 0.3645, 0.503, 0.637, 0.7229], "F-18": [0.511],
         "Lu-177": [0.2084, 0.3213]}
N = 400000


def run():
    res = {"source_to_wall_cm": S_CM, "source_to_person_cm": D_CM, "grid_mm": GRID, "n_hist": N, "B": {}, "se": {}}
    lead = c.MED["lead"]
    for E in sorted({e for v in LINES.values() for e in v}):
        g = GRID if E > 0.3 else GRID[:6]
        B, se = [], []
        for x in g:
            r = ML.point_through([(lead, x / 10.0)], E, S_CM, D_CM, n_hist=N, seed=570)
            B.append(r["B"]); se.append(r["se"])
        res["B"][f"{E}"], res["se"][f"{E}"] = B, se
        print(E, [round(b, 3) for b in B], [round(b, 3) for b in se], flush=True)
    with open(JS, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    run()
