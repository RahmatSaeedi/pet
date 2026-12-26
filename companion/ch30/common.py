"""Chapter 30 shared inputs: every data key the programs use, in one place.

Nuclear data: data/nuclear-data.yml and its overlays (ENSDF via NuDat 3 /
LiveChart; the chapter's overlay data/nuclear.d/ch30.yml adds the NIST photon
tables, the calibration sources and the detector constants). Teaching values:
data/register.d/ch30.yml (group ch30, tag c, ledger A-580 ... A-599) and
Chapter 4's chains04 / gen_ge68 keys by name.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import Report, write_csv  # noqa: E402,F401
import model  # noqa: E402  (companion/ch30/model.py)

LN2 = math.log(2.0)
E_C = 1.602176634e-19


def t30(key: str):
    """A value of register group ch30."""
    return data.reg("ch30." + key)


def qc() -> dict:
    return data.nuclear()["qc_ch30"]


def lam_s(nuclide: str) -> float:
    """Decay constant in 1/s from the evaluated half-life (or the calibration
    set's own half-life for the six calibration sources)."""
    cs = qc()["calib_sources"]
    if nuclide in cs:
        h = cs[nuclide]["half_life"]
        return LN2 / (float(h["value"]) * data.TIME[h["unit"]])
    return LN2 / data.half_life(nuclide, "s")


def lines(nuclide: str) -> list[tuple[float, float]]:
    """(E keV, probability per decay) of the gamma lines; the annihilation
    511 keV line is NOT included (see model.photon_lines)."""
    cs = qc()["calib_sources"]
    if nuclide in cs:
        return [(float(g["E_keV"]), float(g["I_pct"]) / 100.0) for g in cs[nuclide]["gammas"]
                if g["E_keV"] != 511.0]
    return [(float(g["E_keV"]), float(g["I_pct"]) / 100.0)
            for g in data.nuc(nuclide).get("gammas", [])]


def annihilation(nuclide: str) -> float:
    """511 keV photons per decay (2 x positron emission probability)."""
    return float(data.nuc(nuclide).get("annihilation_pct", 0.0)) / 100.0


def gamma_I(nuclide: str, e_keV: float) -> float:
    for e, i in lines(nuclide):
        if abs(e - e_keV) < 0.2:
            return i
    raise KeyError(f"{nuclide}: no line near {e_keV} keV")


def save(rep, name: str) -> None:
    rep.save(f"companion/ch30/expected/{name}.txt")


def csv(name: str, header: list[str], rows: list[list]) -> None:
    write_csv(f"diagrams/data/ch30-{name}.csv", header, rows)
