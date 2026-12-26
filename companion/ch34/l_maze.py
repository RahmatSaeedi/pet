"""Lesson j2: maze and door. (A) PET suite door behind a one-bend maze, with
Chapter 33's duct kernel applied BY NAME; (B) cyclotron maze with a teaching
neutron albedo (placeholder, U-940), printed as RATIOS only: the albedo is the
total returned share, so every reflection carries 1/pi per steradian.
Output: expected/l_maze.txt"""
from __future__ import annotations

import json
import math
import os
import re

import numpy as np

import common as c
from common import Report, m
from homayoun import chapters

def load33(name):
    """Chapter 33 module by name, leaving sys.path and sys.modules as found."""
    import sys
    keep_path, keep_mod = list(sys.path), set(sys.modules)
    try:
        return chapters.load(33, name)
    finally:
        sys.path[:] = keep_path
        for k in set(sys.modules) - keep_mod:
            if k in ("model", "common", "inputs", "checks", "model_adv", "l_sky", "l_duct"):
                del sys.modules[k]


PHOT = m.n_photons_511()       # annihilation photons per F-18 decay (book data)


def ch33_albedo():
    """Dose albedo table (cos, alpha per sr), read BY NAME from Chapter 33's
    handover.json (keys albedo.concrete.0p511MeV.alpha_cos_0pNN)."""
    h = json.load(open(os.path.join(c.HERE, "..", "ch33", "expected", "handover.json"),
                       encoding="utf-8"))
    pre = "albedo.concrete.0p511MeV.alpha_cos_0p"
    keys = sorted(k for k in h if k.startswith(pre))
    cos = [float("0." + k[len(pre):]) for k in keys]
    alpha = [h[k]["value"] for k in keys]
    if len(keys) != 10:
        raise KeyError("expected ten albedo keys from Chapter 33, got %d" % len(keys))
    return {"cos_mid": np.array(cos), "alpha_per_sr": np.array(alpha)}


def photon_maze(s1_m, s2_m, width_m, activity_MBq):
    """Reflected and straight-line air kerma rates (uGy/h) at the door."""
    ma = load33("model_adv")
    m33 = load33("model")
    al = ch33_albedo()
    S = activity_MBq * 1e6 * PHOT
    k = float(m33.air_kerma_response(0.511))
    refl = ma.duct_one_bend(al, s1_m * 100, s2_m * 100, width_m * 100, S, 1.0)
    refl_uGy_h = refl * k * m33.GY_PER_MEV_CM2_G * 3600.0 * 1e6
    r = math.hypot(s1_m, s2_m) * 100
    straight = S / (4 * math.pi * r ** 2) * k * m33.GY_PER_MEV_CM2_G * 3600.0 * 1e6
    return refl_uGy_h, straight


def factor(alpha, area_m2, leg_m):
    """One reflection: a wall of area A returns the TOTAL share alpha of the dose,
    spread by the cosine law; per steradian along the normal that is alpha/pi."""
    return alpha * area_m2 / (math.pi * leg_m ** 2)


def maze_ratio(alpha, area_m2, r0_m, legs):
    """Dose at the door over the dose on the first wall: one factor for the way
    into the mouth and one for each leg."""
    f = factor(alpha, area_m2, r0_m)
    for leg in legs:
        f *= factor(alpha, area_m2, leg)
    return f


def cosine_integral(n=20000):
    """Integral of cos(theta) over the half sphere, by a sum: must be pi."""
    th = (np.arange(n) + 0.5) * (math.pi / 2) / n
    return float(np.sum(np.cos(th) * np.sin(th)) * 2 * math.pi * (math.pi / 2) / n)


def main():
    up = c.UP
    md = c.r("maze_door")
    rep = Report()
    rep.line("Lesson j2: maze and door")
    rep.line("A. PET uptake room, door behind a one-bend maze (Chapter 33 kernel)")
    a0, w = c.A_FDG, 1.2
    refl, straight = photon_maze(md["leg1_m"], md["leg2_m"], w, a0)
    rep.kv("legs (m) / corridor width (m)", f"{md['leg1_m']:.0f}, {md['leg2_m']:.0f} / {w}")
    rep.kv("reflected kerma rate at the door (uGy/h)", refl, ".3e")
    rep.kv("straight line, no wall, 5 m (uGy/h)", straight, ".3e")
    rep.kv("reflected / straight", refl / straight, ".3e")
    r33, _ = photon_maze(md["leg1_m"], md["leg2_m"], 0.3, 1000.0)
    rep.kv("re-run on Ch 33's case: 30 cm duct, 1 GBq (uGy/h)", r33, ".4e")
    rep.line("(one reflection only; whole transport in Ch 33's duct gave 2.1 times this sum)")
    rep.line()
    rep.line("B. Cyclotron maze, RATIOS only (teaching albedo, tag c, U-940)")
    A_, al, r_m = md["mouth_area_m2"], md["albedo_per_leg"], md["r_target_to_mouth_m"]
    legs = (md["leg1_m"], md["leg2_m"])
    rep.kv("integral of cos over the half sphere (pi)", cosine_integral(), ".5f")
    rep.kv("alpha A / pi (m2)", al * A_ / math.pi, ".4f")
    f = 1.0
    for name, leg in (("into the mouth", r_m), ("leg 1", legs[0]), ("leg 2", legs[1])):
        f *= factor(al, A_, leg)
        rep.line(f"  {name:15s} {leg:3.0f} m   factor {factor(al, A_, leg):8.5f}   so far {f:9.2e}")
    rep.kv("door / first wall, alpha 0.3", maze_ratio(al, A_, r_m, legs), ".2e")
    rep.kv("  times lower", 1 / maze_ratio(al, A_, r_m, legs), ".2e")
    rep.kv("one more leg of 4 m: times lower", 1 / factor(al, A_, 4.0), ".0f")
    rep.kv("mouth factor forgotten: dose too high by", 1 / factor(al, A_, r_m), ".0f")
    rep.line("alpha   door / first wall")
    for a_ in (0.15, 0.3, 0.6):
        rep.line(f"{a_:5.2f}   {maze_ratio(a_, A_, r_m, legs):9.2e}   {maze_ratio(a_, A_, r_m, legs) / maze_ratio(al, A_, r_m, legs):6.3f}")
    rep.kv("second leg 8 m instead of 4: ratio", maze_ratio(al, A_, r_m, (legs[0], 8.0)) / maze_ratio(al, A_, r_m, legs), ".3f")
    rep.kv("without pi the ratio would be too high by pi^3", math.pi ** 3, ".1f")
    rep.save("companion/ch34/expected/l_maze.txt")


if __name__ == "__main__":
    main()
