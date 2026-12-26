"""Chapter 23 shared inputs: every data key the programs use, in one place.

Evaluated data (tag a) from data/nuclear-data.yml and overlays: ENDF/B-VIII.0
fission energy release (Ch 6 overlay), AME2020 mass excesses (Ch 3 and this
chapter's overlay), NIST photon coefficients and material properties
(data/nuclear.d/ch23.yml). Benchmark values (tag b) from the register (hrr,
hrr_safety13, water13, hrr_anl) and Chapter 10's named outputs (trap flux
shape). Teaching values (tag c) from data/register.d/ch23.yml (group ch23,
A-440 ... A-459).
"""
from __future__ import annotations

import csv as _csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
ROOT = os.path.dirname(COMP)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import Report  # noqa: E402,F401
import model  # noqa: E402  (companion/ch23/model.py)

MEV_J = model.MEV_J
NA = float(data.constant("NA_per_mol"))


def t23(key: str):
    """Teaching value of this chapter (group ch23, tag c)."""
    return data.reg("ch23." + key)


def d23() -> dict:
    """This chapter's evaluated-data block (nuclear.d/ch23.yml, key data_ch23)."""
    return data.nuclear()["data_ch23"]


def fission_energy() -> dict[str, float]:
    """ENDF/B-VIII.0 MT458 thermal energy release of U-235, MeV."""
    er = data.nuclear()["neutron_xs"]["fission"]["U-235"]["energy_release_MeV"]
    return {k: float(v["value"]) for k, v in er.items()}


def mass_excess(nuclide: str) -> float:
    """AME2020 mass excess, MeV (Ch 3 overlay or this chapter's overlay)."""
    try:
        return data.mass_excess(nuclide)
    except KeyError:
        m = d23()["mass_excess_keV"][nuclide]
        return float(m["value"]) / 1000.0


def s_n(target: str) -> float:
    """Neutron separation energy of the compound nucleus target+n, MeV."""
    el, a = target.split("-")
    compound = f"{el}-{int(a) + 1}"
    return model.separation_energy(mass_excess(compound), mass_excess(target),
                                   data.mass_excess("n"))


def u235_xs() -> tuple[float, float]:
    """2200 m/s capture and fission cross sections of U-235, b."""
    u = data.nuclear()["neutron_xs"]["nuclides"]["U-235"]
    return float(u["sigma_g"]["value"]), float(u["sigma_f"]["value"])


def nu_bar() -> float:
    return float(data.nuclear()["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]["value"])


def photon(material: str, quantity: str = "muen") -> tuple[list[float], list[float]]:
    """NIST mass coefficient table (cm2/g) of a material: energies (MeV) and
    values; quantity 'mu' or 'muen'."""
    p = d23()["photon"]
    return [float(e) for e in p["energies_MeV"]], [float(v) for v in p[quantity][material]]


def photon_at(material: str, e_mev: float, quantity: str = "muen") -> float:
    e, y = photon(material, quantity)
    return model.interp_loglog(e_mev, e, y)


def atomic_weight(el: str) -> float:
    return float(data.nuclear()["atomic_weight"][el]["value"])


def prop(material: str, key: str) -> float:
    """Material property value from data_ch23.materials."""
    return float(d23()["materials"][material][key]["value"])


def water_props(t_c: float) -> dict[str, float]:
    """NIST water properties at 1.7 bar interpolated at t_c (water13 group)."""
    w = data.reg("water13.nist_isobar")
    out = {}
    for k in ("rho", "cp", "mu", "k"):
        out[k] = float(_interp(t_c, w["T_C"], w[k]))
    out["cp"] *= 1000.0                     # kJ/(kg K) -> J/(kg K)
    return out


def _interp(x, xs, ys):
    import numpy as np
    return np.interp(x, [float(v) for v in xs], [float(v) for v in ys])


def ch10_trap_shape() -> tuple[list[float], list[float]]:
    """Chapter 10 equivalent-cylinder fission-density shape q(r) (normalised to
    the fuel average) from its named figure data (we3_trap.py)."""
    path = os.path.join(ROOT, "diagrams", "data", "ch10-trap-flux.csv")
    r, q = [], []
    with open(path, newline="") as fh:
        for row in _csv.DictReader(fh):
            r.append(float(row["r"]))
            q.append(float(row["q"]))
    return r, q


def ch10_handover(key: str) -> float:
    path = os.path.join(COMP, "ch10", "expected", "trap_flux_handover.json")
    with open(path) as fh:
        return float(json.load(fh)["fluxes"][key]["value"])


def write_csv(name: str, header: list[str], rows: list[list]) -> None:
    path = os.path.join(ROOT, "diagrams", "data", f"ch23-{name}.csv")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = _csv.writer(fh)
        w.writerow(header)
        for r in rows:
            w.writerow([f"{v:.6g}" if isinstance(v, float) else v for v in r])


def save(rep: "Report", name: str) -> None:
    rep.save(f"companion/ch23/expected/{name}.txt")


def core_geometry() -> dict[str, float]:
    """Benchmark core geometry: 25 fuel positions of 7.7 x 8.1 cm, 60 cm
    high (hrr.pitch, hrr.active_height, n_standard + n_control)."""
    n = int(data.reg("hrr.n_standard")) + int(data.reg("hrr.n_control"))
    px, py = (float(v) / 10.0 for v in str(data.reg("hrr.pitch")).split("x"))
    h = float(data.reg("hrr.active_height")) / 10.0
    return {"n": n, "px": px, "py": py, "h": h, "volume": n * px * py * h}
