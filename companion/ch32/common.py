"""Chapter 32 shared inputs. Data come from data/nuclear.d/ch32.yml (ENDF/B-VIII.0
decay and neutron files, NIST air), the register group ch32 (teaching values),
and OTHER chapters' hand-overs and outputs READ BY NAME (D-908: one quantity,
one owner). Nothing physical is typed in a program."""
from __future__ import annotations

import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402
import model as m  # noqa: E402  (companion/ch32/model.py)

RETRIEVED = "2026-12-23"
_H: dict = {}


def ho(chapter: int, key: str) -> float:
    """Value of a hand-over key of chapter `chapter`, read by its full name."""
    if chapter not in _H:
        p = os.path.join(ROOT, "companion", f"ch{chapter:02d}", "expected", "handover.json")
        with open(p, encoding="utf-8") as fh:
            _H[chapter] = json.load(fh)
    return float(_H[chapter][key]["value"])


def ho_tag(chapter: int, key: str) -> str:
    ho(chapter, key)
    return _H[chapter][key]["tag"]


def reg(key: str):
    return data.reg("ch32." + key)


def nuc() -> dict:
    return data.nuclear()["photon32"]["nuclides"]


def lines(n: str):
    return nuc()[n]["lines"]


def lam(n: str) -> float:
    return m.decay_const(nuc()[n]["half_life_s"])


def air():
    a = data.nuclear()["air32"]
    return np.array(a["E_MeV"]), np.array(a["mu_en_rho_cm2_g"])


def gamma_K(n: str) -> float:
    E, mu = air()
    return m.air_kerma_constant(lines(n), E, mu)


def pfns():
    p = data.nuclear()["neutron_xs"]["fission"]["U-235"]["pfns_thermal"]
    E = np.array(p["E_eV"]) / 1e6
    chi = np.array(p["chi_per_eV"]) * 1e6            # per MeV
    return E, chi


def o16np():
    d = data.nuclear()["o16_np"]
    return np.array(d["E_MeV"]), np.array(d["sigma_b"])


def read_ch(rel: str) -> str:
    with open(os.path.join(ROOT, rel), encoding="utf-8") as fh:
        return fh.read()


def out(name: str) -> str:
    return f"companion/ch32/expected/{name}.txt"


def printed(rel: str, label: str) -> float:
    """First number after 'label .....' in another chapter's expected output
    (a read BY NAME of a printed value; fails loudly if the label is gone)."""
    txt = read_ch(rel)
    mm = re.search(re.escape(label) + r"[ .]*\s([-+0-9.eE]+)", txt)
    if not mm:
        raise KeyError(f"{label!r} not found in {rel}")
    return float(mm.group(1))


def printed_col(rel: str, label: str, col: int) -> float:
    """Number in column `col` (1-based, after the label) of the first line
    starting with `label` in another chapter's expected output."""
    for ln in read_ch(rel).splitlines():
        if ln.startswith(label):
            return float(ln[len(label):].split()[col - 1])
    raise KeyError(f"{label!r} not found in {rel}")
