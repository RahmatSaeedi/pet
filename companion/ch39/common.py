"""Chapter 39 shared inputs.  Teaching values come from the register group
files (data/register.d/ch39.yml, tag c, A-760 ...), the sigma formulas from group
dispersion_briggs (tag b); group dispersion_fit (tag c) is the second route only.  Other chapters are read by name:
  Chapter 22  decay-heat network and the HRR history helpers (load(22,...))
  Chapter 32  expected/handover.json: Ar-41 production rate and half-life,
              gammaK keys; the ENDF photon lines in data/nuclear.d/ch32.yml
  Chapter 34  NIST attenuation tables in data/nuclear.d/ch34.yml (air)
Nothing here is typed that a data file owns."""
from __future__ import annotations

import csv
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402
import model as m  # noqa: E402

RETRIEVED = "2026-12-24"
EXP = os.path.join(HERE, "expected")

GROUPS = ("noble", "halogen", "alkali", "tellurium", "other")
ELEMENT_GROUP = {"Kr": "noble", "Xe": "noble", "Br": "halogen", "I": "halogen",
                 "Rb": "alkali", "Cs": "alkali", "Te": "tellurium"}


def group_of(name: str) -> str:
    return ELEMENT_GROUP.get(name.split("-")[0], "other")


def reg(path):
    return data.reg(path)


def sigma_coeffs() -> dict:
    return data.reg("dispersion_fit.coefficients")


def ch32(key: str) -> dict:
    with open(os.path.join(COMP, "ch32", "expected", "handover.json"), encoding="utf-8") as fh:
        return json.load(fh)[key]


def air_density_kg_m3() -> float:
    return data.nuclear()["air32"]["density_g_cm3"] * 1000.0


def mu_en_rho_air(E_MeV: float) -> float:
    """mu_en/rho of dry air in m2/kg, log-log interpolation of the NIST table
    in the Chapter 32 overlay (air32)."""
    a = data.nuclear()["air32"]
    v = float(np.exp(np.interp(math.log(E_MeV), np.log(a["E_MeV"]),
                               np.log(a["mu_en_rho_cm2_g"]))))
    return v * 0.1


def mu_air(E_MeV: float) -> float:
    """Linear attenuation of air (1/m) at E, Klein-Nishina on all electrons
    with Z/A of air from the Chapter 34 overlay."""
    za = data.nuclear()["shield_attenuation"]["z_over_a"]["air"]
    return m.mu_air_kn(E_MeV, za, air_density_kg_m3())


def ar41() -> dict:
    """ENDF photon lines, mean photon and beta energy of Ar-41 (Chapter 32)."""
    return data.nuclear()["photon32"]["nuclides"]["Ar-41"]


def c22():
    return load(22, "common")


def net():
    return c22().network()


def write_csv(name: str, header, rows):
    path = os.path.join(EXP, name)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow(r)
    return path


def read_inventory():
    """name -> atoms at shutdown (written by inventory.py)."""
    out = {}
    with open(os.path.join(EXP, "inventory_shutdown.csv"), encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out[r["name"]] = float(r["atoms"])
    return out


def save(r, name: str) -> str:
    return r.save(f"companion/ch39/expected/{name}.txt")


def hl_text(lam: float) -> str:
    t = math.log(2.0) / lam
    for unit, s in (("a", 365.25 * 86400), ("d", 86400.0), ("h", 3600.0), ("min", 60.0)):
        if t >= s:
            return f"{t / s:.3g} {unit}"
    return f"{t:.3g} s"


KEY = ("Kr-85", "Kr-88", "Xe-133", "Xe-135", "I-131", "I-132", "I-133", "I-134",
       "I-135", "Te-132", "Cs-137", "Sr-90", "Ba-140", "Sr-89", "Ru-103")


def load_json36() -> float:
    """I-131 of the core by the saturation formula, Chapter 36 hand-over."""
    p = os.path.join(COMP, "ch36", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return float(json.load(fh)["graded.i131_inventory.hrr"]["value"])
