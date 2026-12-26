"""Chapter 22's ENDF/B-VIII.0 summation of the delayed gamma, read BY NAME.

Chapter 22 owns decay heat and its beta/gamma split after shutdown and at
start-up (D-914). Its program companion/ch22/l_ch23.py prints, for the same
30-day history as this chapter, the summation next to this chapter's
Way-Wigner values. This module reads that output (fractions of the power) and
divides by this chapter's photon share; between the printed times it
interpolates log-log.
"""
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
CH22 = os.path.join(HERE, "..", "ch22", "expected")


def _read(name: str) -> str:
    with open(os.path.join(CH22, name), encoding="utf-8") as fh:
        return fh.read()


def after_shutdown() -> dict:
    """Rows of l_ch23_a.txt: t -> dict of the seven columns."""
    keys = ["ww_tot", "sum_tot", "ww_gam", "sum_gam", "ww_ph", "sum_ph", "ratio"]
    rows = {}
    for ln in _read("l_ch23_a.txt").splitlines():
        p = ln.split()
        if len(p) == 8 and re.fullmatch(r"\d+", p[0]):
            rows[float(p[0])] = dict(zip(keys, (float(x) for x in p[1:])))
    if not rows:
        raise RuntimeError("Chapter 22 output l_ch23_a.txt has no rows")
    s = photon_share()
    k = base_factor()
    for r in rows.values():
        r["ww_ph"] = r["ww_gam"] / s
        r["sum_ph_same_P"] = r["sum_gam"] / s           # Ch 22 fraction of P0 / this chapter's share
        r["sum_ph"] = r["sum_gam"] / s * k               # both on MeV per fission
    return rows


def photon_share() -> float:
    """This chapter's own photon share of the power, so that a change here
    does not have to wait for the next run of Chapter 22."""
    from l_capture import budget
    b = budget()
    return b["photons"] / b["total"]


def base_factor() -> float:
    """Chapter 22 counts its delayed gamma as a fraction of P0 with the
    benchmark's 201.34 MeV per fission (hrr.fissions_per_joule); this
    chapter's photon share is a fraction of its own 198.92 MeV. Delayed
    gamma per fission over core photons per fission therefore carries the
    ratio of the two energies."""
    from common import data, model
    from l_capture import budget
    e_bm = 1.0 / (float(data.reg("hrr.fissions_per_joule")) * model.MEV_J)
    return e_bm / budget()["total"]


def startup() -> dict:
    """Rows of l_ch23_b.txt: label -> (WW total build-up, summation gamma
    build-up, photon heating factor) and the equilibrium delayed share."""
    txt = _read("l_ch23_b.txt")
    out = {"rows": {}}
    m = re.search(r"equilibrium delayed gamma \(1e13 s\), P/P0 \.+ ([\d.]+)", txt)
    out["share_eq"] = float(m.group(1)) / photon_share() * base_factor()
    for ln in txt.splitlines():
        p = ln.split()
        if len(p) == 5 and p[1] in ("min", "h", "d"):
            g = float(p[3])
            out["rows"][p[0] + " " + p[1]] = (float(p[2]), g, 1 - out["share_eq"] * (1 - g))
    return out


def gamma_share() -> dict:
    """Rows of l_ch23_c.txt: t -> summation gamma share of decay power."""
    rows = {}
    for ln in _read("l_ch23_c.txt").splitlines():
        p = ln.split()
        if len(p) == 4 and re.fullmatch(r"\d+", p[0]):
            rows[float(p[0])] = float(p[1])
    return rows


def of_photons(t: float) -> float:
    """Summation delayed gamma as a fraction of the power-on photon heating,
    log-log interpolated between Chapter 22's printed times (held at the
    1 s value below 1 s)."""
    rows = after_shutdown()
    ts = sorted(rows)
    t = max(t, ts[0])
    if t >= ts[-1]:
        return rows[ts[-1]]["sum_ph"]
    for a, b in zip(ts[:-1], ts[1:]):
        if a <= t <= b:
            fa, fb = rows[a]["sum_ph"], rows[b]["sum_ph"]
            w = math.log(t / a) / math.log(b / a)
            return math.exp((1 - w) * math.log(fa) + w * math.log(fb))
    raise ValueError(t)
