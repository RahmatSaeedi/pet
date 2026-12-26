"""Chapter 18 shared inputs: every data key the programs use, in one place.

Nuclear data come from data/nuclear-data.yml and its overlays (ENSDF via
LiveChart, Atlas 2006 via Pritychenko & Mughabghab 2012, Sears 1992, AME2020,
CODATA 2018); teaching values from data/register.d/ch18.yml (group ch18,
tag c, A-340 ... A-359) and Chapter 6's teaching positions (A-100).
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import Report  # noqa: E402,F401
import model  # noqa: E402  (companion/ch18/model.py)

NA = float(data.constant("NA_per_mol"))
E_C = float(data.constant("e_C"))
U_MEV = float(data.constant("u_c2_MeV"))
K_B_EV = float(data.constant("k_B_eV_per_K"))
K_B_J = 1.380649e-23                     # J/K, SI exact (CODATA 2018)
YEAR_S = 365.0 * 86400.0          # teaching year: 365 d in every Ch 18 program


def nx(nuclide: str) -> dict:
    return data.nuclear()["neutron_xs"]["nuclides"][nuclide]


def sigma0(nuclide: str) -> float:
    """2200 m/s capture cross section, b (Atlas else ENDF/B-VII.1)."""
    return float(nx(nuclide)["sigma_g"]["value"])


def sigma0_unc(nuclide: str) -> float:
    return float(nx(nuclide)["sigma_g"].get("unc", 0.0))


def i0(nuclide: str) -> float:
    """Capture resonance integral above 0.5 eV, b."""
    return float(nx(nuclide)["I_g"]["value"])


def i0_unc(nuclide: str) -> float:
    return float(nx(nuclide)["I_g"].get("unc", 0.0))


def g_w(nuclide: str) -> float:
    return float(nx(nuclide)["g_g"]["value"])


def sigma_a(nuclide: str) -> float:
    return float(nx(nuclide)["sigma_a"]["value"])


def sigma_f235() -> float:
    return float(nx("U-235")["sigma_f"]["value"])


def mass_u(nuclide: str) -> float:
    """Atomic mass in u from the AME2020 mass excess (keV)."""
    a = int(nuclide.split("-")[1].rstrip("m"))
    return a + data.mass_excess(nuclide) / U_MEV


def delta_kev(nuclide: str) -> float:
    return data.mass_excess(nuclide) * 1000.0


def lam(nuclide: str) -> float:
    """Decay constant, 1/s."""
    return math.log(2.0) / data.half_life(nuclide, "s")


def gamma_line(nuclide: str, e_kev: float) -> tuple[float, float]:
    """(I_gamma as a fraction, its uncertainty) of the line nearest e_kev."""
    gs = data.nuc(nuclide)["gammas"]
    g = min(gs, key=lambda x: abs(float(x["E_keV"]) - e_kev))
    return float(g["I_pct"]) / 100.0, float(g.get("I_unc", 0.0)) / 100.0


def molar(element: str) -> float:
    return float(data.nuclear()["atomic_weight"][element]["value"])


def abundance(nuclide: str) -> float:
    return data.abundance(nuclide)


def conv(key: str) -> float:
    return float(data.nuclear()["neutron_xs"]["conventions"][key]["value"])


E0 = None
ECD = None


def _init_conventions():
    global E0, ECD
    E0 = conv("E0_eV")
    ECD = conv("E_cd_eV")


_init_conventions()


def mu_rho(element: str, e_mev: float) -> float:
    """NIST mu/rho (cm2/g), log-log interpolation in the ch18 foil table."""
    t = data.nuclear()["photon_attenuation"]["ch18_foils"]
    es = t["energies_MeV"]
    vs = t["mu_rho_cm2_g"][element]
    for i in range(len(es) - 1):
        if es[i] <= e_mev <= es[i + 1]:
            x = math.log(e_mev / es[i]) / math.log(es[i + 1] / es[i])
            return math.exp(math.log(vs[i]) + x * math.log(vs[i + 1] / vs[i]))
    raise ValueError("energy outside the table")


def reg(key: str):
    return data.reg(key)


def t18(key: str):
    return data.reg("ch18." + key)


def position(name: str) -> tuple[float, float]:
    """Chapter 6 teaching position: (phi_th, f) by name (A-100)."""
    pos = data.reg("spectra06.positions")
    i = pos.index(name)
    return float(data.reg("spectra06.phi_th")[i]), float(data.reg("spectra06.f_ratio")[i])


def save(rep, name: str) -> None:
    rep.save(f"companion/ch18/expected/{name}.txt")


def csv(name: str, header: list[str], rows: list[list]) -> None:
    from homayoun.report import write_csv
    write_csv(f"diagrams/data/ch18-{name}.csv", header, rows)
