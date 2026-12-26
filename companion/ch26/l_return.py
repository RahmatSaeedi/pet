"""Lesson sec-ch26-f-single: how often does a neutron that leaves a target come back?
Transport Monte Carlo of a long cylinder in water (one speed, isotropic scattering with
the transport cross section 1/(3D), Chapter 10's water constants): return probability w,
return number r = w/(1 - w), against the diffusion value L K0/(4 D K1) - 1/2.
Writes expected/return_table.json, which every other program reads.

    python companion/ch26/l_return.py
"""
from __future__ import annotations

import json
import os

import numpy as np

from common import HERE, Report, model, save, t26, water_two_group, write_csv

RADII = (0.005, 0.01, 0.02, 0.03, 0.04, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.5, 2.0)


def main() -> None:
    w = water_two_group()
    n = int(t26("bodies")["mc_n"])
    rng = np.random.default_rng(int(t26("bodies")["mc_seed"]))
    rep = Report()
    rep.line("Return of a thermal neutron to a long cylinder in water")
    rep.kv("histories per radius", n, "d")
    rep.kv("transport mean free path 3 D", 3 * w["D2"], ".4f", "cm")
    rows, rs = [], []
    for r in RADII:
        q, se = model.return_number_mc(r, w["D2"], w["Sa2"], n, rng)
        dif = model.return_number_diffusion(r, w["D2"], w["L2"])
        rs.append(q)
        rows.append([r, q / (1 + q), q, se, dif])
    rep.table(["R cm", "w", "r MC", "se", "r diffusion"], rows, [".3f", ".4f", ".4f", ".4f", ".4f"])
    rep.line("w = probability of at least one return; r = w/(1 - w) = mean number of")
    rep.line("returns if the target lets every neutron pass; F_inc = 1/(1 + P r)")
    rep.line("diffusion: L K0(R/L)/(4 D K1(R/L)) - 1/2, negative for thin wires")
    save(rep, "l_return")
    with open(os.path.join(HERE, "expected", "return_table.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"R_cm": list(RADII), "r": rs, "se": [x[3] for x in rows], "histories": n,
                   "note": "long cylinder in water, one speed, isotropic scattering"}, fh, indent=1)
    write_csv("return", ["R", "mc", "diff"], [[x[0], x[2], x[4]] for x in rows])


if __name__ == "__main__":
    main()
