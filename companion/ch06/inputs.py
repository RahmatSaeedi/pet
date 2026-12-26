"""Chapter 6 inputs: every data key in one place (data/nuclear.d/ch06.yml,
data/register.d/ch06.yml and the base files)."""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
import model  # noqa: E402

U_MEV = 931.49410242


def nx() -> dict:
    return data.nuclear()["neutron_xs"]


def xs(nuclide: str, q: str) -> float:
    """A 2200 m/s quantity (sigma_g, sigma_f, sigma_a, sigma_s_free,
    sigma_s_bound, g_g, g_f, I_g, I_f) of a nuclide."""
    return float(nx()["nuclides"][nuclide][q]["value"])


def xs_entry(nuclide: str, q: str) -> dict:
    return nx()["nuclides"][nuclide][q]


def has(nuclide: str, q: str) -> bool:
    return q in nx()["nuclides"].get(nuclide, {})


def element(el: str) -> dict:
    return nx()["elements"][el]


def conv(key: str) -> float:
    return float(nx()["conventions"][key]["value"])


def atomic_weight(el: str) -> float:
    return float(data.nuclear()["atomic_weight"][el]["value"])


def isotope_mass(nuclide: str) -> float:
    """Atomic mass in g/mol (u) from the AME2020 mass excess."""
    a = int(nuclide.split("-")[1].rstrip("m"))
    return a + data.mass_excess(nuclide) / U_MEV


def mass_number(nuclide: str) -> int:
    return int(nuclide.split("-")[1].rstrip("m"))


def resonances(nuclide: str) -> dict:
    """Resonance set: dict with rows [[E0, J, Gn, Gg]], AWR, spin, radius."""
    r = nx()["resonances"][nuclide]
    return {"rows": [list(map(float, x)) for x in r["rows"]], "awr": float(r["AWR"]),
            "spin": float(r["spin"]), "radius_fm": float(r["scattering_radius_fm"]),
            "upper": float(r["resolved_upper_eV"]), "formalism": r["formalism"]}


def u235() -> dict:
    return nx()["fission"]["U-235"]


def pfns():
    p = u235()["pfns_thermal"]
    return p["E_eV"], p["chi_per_eV"]


def reg(key: str):
    return data.reg(key)


def density(el: str) -> float:
    return float(data.reg(f"materials06.density_{el}"))


def positions():
    names = data.reg("spectra06.positions")
    return [dict(name=n, phi_th=float(p), f=float(f), alpha=float(a))
            for n, p, f, a in zip(names, data.reg("spectra06.phi_th"),
                                  data.reg("spectra06.f_ratio"),
                                  data.reg("spectra06.alpha"))]


def position(name: str) -> dict:
    return next(p for p in positions() if p["name"] == name)


# free-atom scattering cross sections of the moderators (sigma_s_free)
MODERATOR_NUCLIDES = {"H": "H-1", "D": "H-2", "Be": "Be-9", "C": "C", "O": "O-16"}


def awr_of(nuclide: str) -> float:
    """Mass ratio A = M/m_n for kinematics (D-902), from the AME2020 atomic
    mass. Graphite ("C") uses C-12 (A = 11.8969, the ENDF AWR of C-12);
    natural carbon 12.011/m_n = 11.908 changes xi by about 0.1 %."""
    mn_u = data.constant("m_n_c2_MeV") / U_MEV
    if nuclide == "C":
        return isotope_mass("C-12") / mn_u
    return isotope_mass(nuclide) / mn_u


def awr_natural_carbon() -> float:
    """12.011 (CIAAW standard atomic weight) / m_n, for comparison only."""
    return atomic_weight("C") / (data.constant("m_n_c2_MeV") / U_MEV)
