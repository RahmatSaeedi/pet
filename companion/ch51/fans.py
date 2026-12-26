"""Chapter 51 fan network: three rooms, each with its own exhaust fans, some of which push
into one common duct. The three-room lesson fixes the flows; here every fan has a curve, so a
flow is an answer and not an input. The filter of each old fan is chosen so that the base state
reproduces the three-room lesson exactly (0.12 and 0.06 m3/s)."""
from __future__ import annotations

import math
import random

from scipy.optimize import root

import model as m

ROOMS = ("c", "l", "h")                       # corridor, laboratory, hot cell


def rise(f: dict, q: float, s: float = 1.0) -> float:
    """Pressure rise of a fan at speed share s: dp0 (s^2 - q|q| / q0^2). A fan pushed backwards resists."""
    return f["dp0"] * (s * s - q * abs(q) / f["q0"] ** 2)


def fit_filter(f: dict, q: float, p_room: float, p_duct: float) -> float:
    """Filter resistance (Pa per m3/s) that makes the branch carry q between p_room and p_duct."""
    return (p_room + rise(f, q) - p_duct) / q


def solve(net: dict, fans: list, k_duct: float, Cd: float = 0.6, rho: float = 1.2, supply=None):
    """fans: dicts with room ('c','l','h' or 'x' = a space outside the network), dp0, q0, a, and optional
    load (filter factor), s (speed share), duct ('J' common, 'own'), fixed (a constant flow instead of a curve).
    Returns (pressures, fan flows, opening flows, pressure in the common duct)."""
    A = {k: net[k] for k in ("A_corr_lab_m2", "A_lab_cell_m2", "A_corr_out_m2", "A_lab_out_m2", "A_cell_out_m2")}
    S = net["supply_corridor_m3_s"] if supply is None else supply
    live = [i for i, f in enumerate(fans) if "fixed" not in f]

    def unpack(x):
        p = dict(zip(ROOMS, x[:3]))
        q = [f.get("fixed", 0.0) for f in fans]
        for j, i in enumerate(live):
            q[i] = 0.1 * x[3 + j]
        fl = dict(cl=m.orifice_Q(A["A_corr_lab_m2"], p["c"] - p["l"], Cd, rho),
                  lh=m.orifice_Q(A["A_lab_cell_m2"], p["l"] - p["h"], Cd, rho),
                  c0=m.orifice_Q(A["A_corr_out_m2"], p["c"], Cd, rho),
                  l0=m.orifice_Q(A["A_lab_out_m2"], p["l"], Cd, rho),
                  h0=m.orifice_Q(A["A_cell_out_m2"], p["h"], Cd, rho))
        qJ = sum(qi for f, qi in zip(fans, q) if f.get("duct", "J") == "J")
        return p, q, fl, k_duct * qJ * abs(qJ)

    def res(x):
        p, q, fl, pJ = unpack(x)
        out = {r: sum(qi for f, qi in zip(fans, q) if f["room"] == r) for r in ROOMS}
        r = [100 * (S - fl["cl"] - fl["c0"] - out["c"]), 100 * (fl["cl"] - fl["lh"] - fl["l0"] - out["l"]),
             100 * (fl["lh"] - fl["h0"] - out["h"])]
        for i in live:
            f, qi = fans[i], q[i]
            p_out = pJ if f.get("duct", "J") == "J" else k_duct * qi * abs(qi)
            r.append((p.get(f["room"], 0.0) + rise(f, qi, f.get("s", 1.0)) - f["a"] * f.get("load", 1.0) * qi - p_out) / 50)
        return r

    rng = random.Random(51)
    starts = [[2.0, -5.0, -10.0] + [0.8] * len(live)]
    starts += [[rng.uniform(-40, 20) for _ in range(3)] + [rng.uniform(-0.5, 3) for _ in live] for _ in range(300)]
    best = None                                   # near lab>cell = 0 the square root is steep: keep the best start
    for i, x0 in enumerate(starts):
        s = root(res, x0, tol=1e-12)
        err = max(abs(v) for v in s.fun)
        if best is None or err < best[0]:
            best = (err, s.x)
        if best[0] < (1e-9 if i < 60 else 1e-4):
            return unpack(best[1])
    raise RuntimeError("no balance found")


def base_fans(R) -> tuple:
    """(laboratory fan, cell fan, new fan, duct constant) from the register, filters fitted to the base flows."""
    net, sh, op = R("network"), R("shared"), R("opening")
    p, _, _ = m.solve_cascade(net, op["Cd"], op["rho_air_kg_m3"])
    k = sh["k_duct_Pa_per_m3s2"]
    pJ = k * (net["extract_lab_m3_s"] + net["extract_cell_m3_s"]) ** 2
    lab = dict(room="l", dp0=sh["lab_dp0_Pa"], q0=sh["lab_q0_m3_s"])
    cell = dict(room="h", dp0=sh["cell_dp0_Pa"], q0=sh["cell_q0_m3_s"])
    lab["a"] = fit_filter(lab, net["extract_lab_m3_s"], p[1], pJ)
    cell["a"] = fit_filter(cell, net["extract_cell_m3_s"], p[2], pJ)
    new = dict(room="l", dp0=sh["new_dp0_Pa"], q0=sh["new_q0_m3_s"], a=sh["new_a_Pa_per_m3s"])
    return lab, cell, new, k


def gap_leak(net, p, Cd=0.6, rho=1.2):
    return -m.orifice_Q(net["A_cell_out_m2"], p, Cd, rho)
