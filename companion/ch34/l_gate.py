"""Lesson e-curve, "do we trust our own curve?": change ONE thing at a time.
Chapter 33's point-source program (point_through) with the 511 keV photons of
F-18, 20 cm of concrete and 2 cm of lead:
  parallel beam, air kerma            the curve of this chapter
  point source, air kerma             only the geometry changed
  parallel beam, H*(10)               only the dose quantity changed
  point source, H*(10)                both
in the geometry of the GATE paper (source 1 m before the wall) and in that of
the chapter's own room. H*(10) stands for the tissue dose at 1 cm depth that
GATE scored. The runs are kept in expected/gate_test.json; --refresh repeats
them (minutes). Output: expected/l_gate.txt"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

import common as c
from common import Report, m, data

OUT = os.path.join(c.HERE, "expected", "gate_test.json")
N_POINT, N_BEAM = 6000000, 1000000
WALLS = (("concrete", 20.0), ("Pb", 2.0))
# (name, source to wall cm, point behind the wall cm)
GEOMETRY = {"GATE paper": (100.0, 5.0), "own room": (200.0, 30.0)}


def hstar10(E):
    """Ambient dose equivalent per photon fluence (pSv cm2), log-log."""
    t = data.nuclear()["hstar10_photon"]
    return np.exp(np.interp(np.log(np.asarray(E, float)), np.log(t["E_MeV"]), np.log(t["h"])))


def runs(refresh=False):
    if os.path.exists(OUT) and not refresh:
        return json.load(open(OUT, encoding="utf-8"))
    from homayoun.chapters import load
    ml, m33 = load(33, "model_layers"), load(33, "model")
    med = {"Pb": m33.make_medium("lead"), "concrete": m33.make_medium("concrete")}
    resp = {"kerma": m33.air_kerma_response, "H10": hstar10}
    res = {}
    for mat, x in WALLS:
        lay = [(med[mat], x)]
        for q, f in resp.items():
            r = ml.plane_wall(lay, m.E511, n_hist=N_BEAM, seed=77, response=f, chunk=25000)
            res[f"{mat}|beam|{q}"] = {"B": r["uncollided"] + r["response"], "se": float(r["se_response"]), "n": N_BEAM}
            for g, (zf, zb) in GEOMETRY.items():
                r2 = ml.point_through(lay, m.E511, zf, zf + x + zb, n_hist=N_POINT, seed=78, response=f, chunk=25000)
                u = math.exp(-r2["X"])
                res[f"{mat}|{g}|{q}"] = {"B": float(r2["B"]) * u, "se": float(r2["se"]) * u, "n": N_POINT}
                print(mat, g, q, res[f"{mat}|{g}|{q}"], flush=True)
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(res, fh, indent=1)
    return res


def ratios(res, mat, geo):
    """(geometry alone, quantity alone, both) over the parallel beam in air kerma, with se."""
    b = res[f"{mat}|beam|kerma"]
    out = []
    for k in (f"{mat}|{geo}|kerma", f"{mat}|beam|H10", f"{mat}|{geo}|H10"):
        v = res[k]
        out.append((v["B"] / b["B"], v["B"] / b["B"] * math.hypot(v["se"] / v["B"], b["se"] / b["B"])))
    return out


def main():
    res = runs("--refresh" in sys.argv)
    rep = Report()
    rep.line("One change at a time: transmission over that of the parallel beam in air kerma")
    rep.line(f"n = {N_BEAM} (beam), {N_POINT} (point); se in brackets")
    for mat, x in WALLS:
        xs, bs, _ = c.curve(mat)
        ours = c.b_of(x, mat)
        rep.line()
        b = res[f"{mat}|beam|kerma"]
        rep.line(f"{mat}, {x:.0f} cm: B beam, air kerma {b['B']:.5f} ({b['se']:.5f})")
        rep.line(f"  curve of the chapter {ours:.5f}")
        rep.kv("GATE fit over the curve of the chapter", m.archer_b(x, *c.gate(mat)) / ours, ".3f")
        for g in GEOMETRY:
            for name, (v, se) in zip(("point source alone", "H*(10) alone", "both"), ratios(res, mat, g)):
                rep.line(f"  {g:12s} {name:20s} {v:6.3f} ({se:.3f})")
    g = ratios(res, "concrete", "own room")[0][0]
    lam = (c.mc_x(0.0465 / 1.1, "concrete") - c.mc_x(0.0465 * 1.1, "concrete")) / (2 * math.log(1.1))
    rep.line()
    rep.kv("own room, geometry alone: concrete added (cm)", lam * math.log(g), ".2f")
    rep.kv("own room, both: concrete added (cm)", lam * math.log(ratios(res, "concrete", "own room")[2][0]), ".2f")
    rep.kv("H*(10) over air kerma, 511 keV (Sv/Gy)", float(hstar10(0.511)) / (0.511 * m.muen_rho("air", 0.511) * 160.2176634), ".3f")
    rep.save("companion/ch34/expected/l_gate.txt")


if __name__ == "__main__":
    main()
