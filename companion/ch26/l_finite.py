"""Lesson sec-ch26-h-capacity: the three Chapter 25 targets with their REAL length, alone
and four at 2.2 cm, by the reversed transport Monte Carlo (model.mc_born_inside), against
the chain S = G F_inc and the mutual factor of infinitely long rods. The rods of the linear
system are infinite, the targets are 4 mm to 4 cm long: the chain gives too few captures, and
this program says by how much. Writes expected/finite.json; l_capacity.py uses the real-length
values g_real, s_real and mutual_real for the capacity.

    python companion/ch26/l_finite.py
"""
from __future__ import annotations

import json
import math
import os

import numpy as np

import l_capacity as cap
from common import BARN, HERE, Report, atomic_weight, data, lu2o3_molar, lu_pellet_xs, model, save, t26
import l_resonance as res

D2, SA2 = cap.D2, cap.W["Sa2"]
KT = 8.617333e-5 * 311.15


def length_of(k: str, t: dict) -> float:
    s = data.reg("ch25.schedule")
    mg = {"Lu": s["unit_lu_mg"] * lu2o3_molar() / (2 * atomic_weight("Lu")), "Te": s["unit_te_g"] * 1000.0,
          "Cu": s["unit_cu_mg"]}[k]
    return mg * 1e-3 / t["rho"] / (math.pi * t["r"] ** 2)


def energies(k: str, t: dict, n: int, rng):
    """(sig_a, sig_s, thermal) per history; energies from the thin CAPTURE spectrum."""
    if k == "Lu":
        lx = lu_pellet_xs(cap.basis("Lu", "theta_Lu176"))
        e, c_, tot, _ = cap.CACHE["Lu-176"]
        w = res.flux(e, "trap") * c_
        cdf = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(e))])
        en = np.interp(rng.random(n), cdf / cdf[-1], e)
        sc = np.interp(en, e, c_)
        st = np.maximum(np.interp(en, e, tot), sc)
        return (lx["n176"] * sc * BARN + lx["bg_a0"] * np.sqrt(model.E_2200 / en),
                lx["n176"] * (st - sc) * BARN + lx["bg_s"], en < res.E_CD)
    # 1/v absorber in a Maxwellian: capture spectrum = flux E exp(-E/kT) x E^-1/2 (gamma law, shape 3/2)
    en = rng.gamma(1.5, KT, n)
    return t["sa"] * np.sqrt(model.E_2200 / en), np.full(n, t["ss"]), np.ones(n, bool)


def g_alone(k: str, t: dict, height: float, n: int, rng) -> float:
    """G of the real body: no neutron returns (every history counted as non-thermal in the walk)."""
    sa, ss, th = energies(k, t, n, rng)
    return float(model.mc_born_inside([(0.0, 0.0)], t["r"], height, sa, ss, np.zeros(n, bool), D2, SA2, rng).mean())


def main(n: int = 600000) -> dict:
    sp = float(t26("layouts")["spacing_cm"])
    four = [(0.0, 0.0), (sp, 0.0), (0.0, sp), (sp, sp)]
    rng = np.random.default_rng(int(t26("bodies")["mc_seed"]))
    rep = Report()
    rep.line("Captures per atom over the empty-trap rate: chain with infinite rods against")
    rep.line(f"the Monte Carlo of the real cylinders ({n} histories, se below 0.0007)")
    rows, out = [], {}
    for k in ("Lu", "Te", "Cu"):
        t = cap.target(k)
        af = cap.array_factor(t, 4, sp)
        lg = length_of(k, t)
        v = []
        for h, rods in ((math.inf, [(0.0, 0.0)]), (lg, [(0.0, 0.0)]), (lg, four)):
            sa, ss, th = energies(k, t, n, rng)
            v.append(float(model.mc_born_inside(rods, t["r"], h, sa, ss, th, D2, SA2, rng).mean()))
        rows.append([k, t["r"], lg, t["s"], v[0], v[1], t["s"] * af, v[2], 100 * (v[2] / (t["s"] * af) - 1), v[2] / v[1]])
        out[k] = dict(length_cm=lg, s_long=t["s"], mc_long=v[0], s_real=v[1], s4_chain=t["s"] * af, s4_real=v[2],
                      mutual_chain=af, mutual_real=v[2] / v[1], g_long=t["g"])
    rng = np.random.default_rng(1 + int(t26("bodies")["mc_seed"]))
    for k in ("Lu", "Te", "Cu"):
        out[k]["g_real"] = g_alone(k, cap.target(k), out[k]["length_cm"], n, rng)
    rep.table(["tgt", "R cm", "L cm", "chain", "MC inf", "MC real", "chain x4", "MC 4", "4: %", "mutual"], rows,
              ["", ".2f", ".3f", ".4f", ".4f", ".4f", ".4f", ".4f", "+.1f", ".4f"])
    rep.line("chain = G F_inc of the infinite cylinder; chain x4 = times the mutual")
    rep.line("factor of infinite rods; '4: %' = Monte Carlo over chain x4;")
    rep.line("mutual = MC 4 over MC real")
    rep.line()
    rep.line("Split of the single real target, S = G F_inc")
    rep.table(["tgt", "G long", "G real", "F long", "F real", "S long", "S real"],
              [[k, o["g_long"], o["g_real"], o["s_long"] / o["g_long"], o["s_real"] / o["g_real"], o["s_long"], o["s_real"]]
               for k, o in out.items()], [""] + [".4f"] * 6)
    save(rep, "l_finite")
    with open(os.path.join(HERE, "expected", "finite.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
    return out


if __name__ == "__main__":
    main()
