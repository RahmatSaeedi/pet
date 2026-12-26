"""Chapter 24 shared imports and inputs read BY NAME from other chapters.

Owners (D-908): fast and thermal fluxes of the HRR come from the published
ANL values held by Chapter 10's register group `hrr_anl`; burnup units from
Chapter 14's printed output l_units.txt; the provisional thermal state
(film coefficient, velocity, mean heat flux) from Chapter 13's
thermal_params.txt until the Chapter 19/21 hand-overs are verified; the
fission spectrum from Chapter 6's data (ENDF/B-VIII.0 PFNS).
"""
from __future__ import annotations

import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import Report, write_csv, ROOT  # noqa: E402,F401
import model  # noqa: E402  (companion/ch24/model.py)

R = data.reg


def nuc():
    return data.nuclear()


def read_kv(rel_path: str, key: str) -> float:
    """First number after the dotted leader of the line that starts with
    `key` in another chapter's expected output (read by name)."""
    with open(os.path.join(ROOT, rel_path), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(key):
                rest = line[len(key):]
                m = re.search(r"\.{2,}\s*([-+0-9.eE]+)", rest)
                if m:
                    return float(m.group(1))
    raise KeyError(f"{key!r} not found in {rel_path}")


def read_row(rel_path: str, first: str) -> list[str]:
    """Whitespace-split cells of the first table row starting with `first`."""
    with open(os.path.join(ROOT, rel_path), encoding="utf-8") as fh:
        for line in fh:
            cells = line.split()
            if cells and cells[0] == first:
                return cells
    raise KeyError(f"row {first!r} not found in {rel_path}")


# ---------------------------------------------------------------- fluxes

def anl_fluxes(state: str = "bol") -> dict[str, float]:
    """ANL LEU core and trap fluxes (n/cm2/s), TECDOC-233 App. F-1 Table 11."""
    v = R(f"hrr_anl.flux_leu_{state}")
    keys = ["core_g1", "core_g2", "core_fast", "core_thermal",
            "trap_avg", "trap_centre", "trap_centre_mid"]
    return dict(zip(keys, v))


ANL_G1_LOW_EV = 5531.0      # lower bound of the ANL fast group (TECDOC-233)
ANL_G2_LOW_EV = 0.625


def endf():
    return nuc()["endf_ch24"]


def edges() -> np.ndarray:
    return np.array(endf()["edges_eV"], float)


def chi() -> np.ndarray:
    p = nuc()["neutron_xs"]["fission"]["U-235"]["pfns_thermal"]
    return model.chi_bins(edges(), np.array(p["E_eV"], float),
                          np.array(p["chi_per_eV"], float))


def core_fast_spectrum(state: str = "bol") -> dict:
    """Teaching model of the ANL core-average fast group (A-460): 1/E part
    with the per-lethargy amplitude of the ANL epithermal group, joined at
    the Chapter 6 fission join energy, plus a fission-shaped part scaled to
    the ANL group-1 total."""
    f = anl_fluxes(state)
    phi_e = f["core_g2"] / np.log(ANL_G1_LOW_EV / ANL_G2_LOW_EV)
    e_join = R("spectra06.fission_join_eV")
    s = model.fast_spectrum_bins(edges(), chi(), phi_e, e_join, f["core_g1"],
                                 ANL_G1_LOW_EV)
    s.update(phi_e=phi_e, e_join=e_join, phi_g1=f["core_g1"])
    return s


# ---------------------------------------------------------------- other chapters

CH13_THERMAL = "companion/ch13/expected/thermal_params.txt"
CH14_UNITS = "companion/ch14/expected/l_units.txt"


CH10_TRAP = "companion/ch10/expected/trap_flux_handover.json"


def position_phi_th() -> list[float]:
    """Thermal flux (n v0) of the four teaching positions, in the order of
    spectra06.positions (trap, in-core, graphite reflector, pneumatic).
    Trap and in-core are read by name from Chapter 10's hand-over (ANL BOL,
    converted with the Chapter 6 spectrum: tag c). The reflector and the
    pneumatic position have no Chapter 10 value and keep Chapter 6's teaching
    values (spectra06.phi_th, tag c)."""
    import json
    with open(os.path.join(ROOT, CH10_TRAP), encoding="utf-8") as fh:
        fl = json.load(fh)["fluxes"]
    phi = list(R("spectra06.phi_th"))
    phi[0] = fl["anl.bol.phi_th.trap_vol_avg.axial_avg"]["value"]
    phi[1] = fl["anl.bol.phi_th.fuel_avg.axial_avg"]["value"]
    return phi


def owner_handover(chapter: int) -> dict:
    """An owner chapter's final hand-over JSON (Chapters 19 and 21)."""
    import json
    p = os.path.join(ROOT, f"companion/ch{chapter:02d}/expected/handover.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def ch13_thermal() -> dict[str, float]:
    """Provisional thermal state of the HRR (Chapter 13 two-node model)."""
    return {"h_W_m2K": read_kv(CH13_THERMAL, "film coefficient h"),
            "v_m_s": read_kv(CH13_THERMAL, "channel velocity"),
            "q_mean_kW_m2": read_kv(CH13_THERMAL, "mean heat flux, all of P / A"),
            "dT_core_K": read_kv(CH13_THERMAL, "coolant rise inlet->outlet")}


def ch14_mwd(b_percent: int) -> float:
    """MWd per standard element at burnup B % (Chapter 14 l_units table)."""
    row = read_row(CH14_UNITS, str(b_percent))
    return float(row[2])


CH14_ENERGY = "companion/ch14/expected/l_energy.txt"


def fissions_per_mwd() -> float:
    """Fissions per MWd (Chapter 14, benchmark convention 3.1e10 /J)."""
    return read_kv(CH14_ENERGY, "fissions per MWd")


def read_label_numbers(rel_path: str, label: str) -> list[float]:
    """Numbers that follow a (possibly multi-word) row label in a table."""
    with open(os.path.join(ROOT, rel_path), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(label):
                return [float(x) for x in line[len(label):].split()]
    raise KeyError(f"{label!r} not found in {rel_path}")


DS2_CYCLE = "companion/ch18/expected/ds2_cycle.txt"


def ds2_year() -> dict[str, float]:
    """DS-II CDR year on the hot cycle (owner Ch 14/15, gathered in DS-II)."""
    fpd = read_label_numbers(DS2_CYCLE, "full-power days per year")[1]
    cyc = read_label_numbers(DS2_CYCLE, "full-power days per cycle")[1]
    step = read_label_numbers(DS2_CYCLE, "burnup step per cycle, %")[1]
    return {"fpd_per_year": fpd, "fpd_per_cycle": cyc, "step_pct": step,
            "discharge_pct": read_kv(DS2_CYCLE, "discharge burnup (DS-II basis)")}
