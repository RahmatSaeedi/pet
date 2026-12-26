r"""Chapter 68 shared inputs, every one read BY NAME from its owner.

Routes:
  Ch 14  expected/*.txt   cycle, full-power days, elements per year, fissions per MWd  (read_kv)
  Ch 22  expected/*.txt   decay power of one standard element (read_row); model for later years
  Ch 24  register/overlay 304L composition, Al-6061 midpoints, Ni cross sections, 40 a, positions, water gaps,
                          0.05 discount rate, tritium table in expected/l_be_chain.txt
  Ch 25  model            simple_growth (activation growth); rate_capture
  Ch 32  handover.json    gammaK.Co-60, gammaK.Cs-137_with_Ba-137m, spent-fuel photon power
  Ch 33  handover.json    water mu (no_coherent) AND the G-P buildup of the SAME producer
  Ch 59  register/model   concrete traces, Eu-152 constants, concrete activation functions
  Ch 30  handover.json    detection-limit method
Chapter 68's own teaching values are register group decom68 (A-1340 ... A-1352, tag c). Raw strings only."""
from __future__ import annotations

import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402

RETRIEVED = "2026-12-05"
YEAR = 365.25 * 86400.0
_H: dict = {}


def A(name: str):
    return data.reg("decom68." + name)


def out(name: str) -> str:
    return f"companion/ch68/expected/{name}.txt"


def save(report, name: str) -> None:
    """Write only when the calling module is run as a program (an import never rewrites the book)."""
    import inspect
    if inspect.currentframe().f_back.f_globals.get("__name__") == "__main__":
        report.save(out(name))


def ho(chapter: int, key: str) -> float:
    if chapter not in _H:
        with open(os.path.join(ROOT, "companion", f"ch{chapter:02d}", "expected", "handover.json"), encoding="utf-8") as fh:
            _H[chapter] = json.load(fh)
    return float(_H[chapter][key]["value"])


def read_kv(rel: str, key: str) -> float:
    """First number after the dotted leader of the line starting with key, in another chapter's expected output."""
    with open(os.path.join(ROOT, rel), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(key):
                mt = re.search(r"\.{2,}\s*([-+0-9.eE]+)", line[len(key):])
                if mt:
                    return float(mt.group(1))
    raise KeyError(f"{key!r} not in {rel}")


def read_row(rel: str, first: str) -> list[str]:
    with open(os.path.join(ROOT, rel), encoding="utf-8") as fh:
        for line in fh:
            cells = line.split()
            if cells and cells[0] == first:
                return cells
    raise KeyError(f"row {first!r} not in {rel}")


def read_row2(rel: str, first: str, second: str) -> list[str]:
    """Row whose first TWO cells are `first second` (rows labelled '1 d', '10 a')."""
    with open(os.path.join(ROOT, rel), encoding="utf-8") as fh:
        for line in fh:
            cells = line.split()
            if len(cells) > 2 and cells[0] == first and cells[1] == second:
                return cells
    raise KeyError(f"row {first} {second!r} not in {rel}")


# ---- Chapter 14: operating pattern (owner of burnup and energy per element)
C14 = "companion/ch14/expected/l_hrr_cycle.txt"
C14_EL = "companion/ch14/expected/we5_elements.txt"
C14_EN = "companion/ch14/expected/l_energy.txt"
FPD_CYCLE = read_kv(C14, "full-power days per cycle")        # 40.14 d
CYCLES_PER_YEAR = read_kv(C14, "cycles per year")            # 7.749
FPD_PER_YEAR = read_kv(C14, "full-power days per year")      # 311.0
DUTY = read_kv(C14, "time fraction at power")                # 0.8515
OUTAGE_D = read_kv(C14, "teaching outage between cycles")    # 7 d
ENERGY_YEAR_MWD = read_kv(C14, "energy per year")            # 3110 MWd
ELEMENTS_PER_YEAR = read_kv(C14_EL, "physical elements per year")   # 19.37
STORAGE_A = read_kv(C14_EL, "storage time (teaching)")       # 10 a
ELEMENTS_STORED = read_kv(C14_EL, "elements in storage after it")   # 194
FISSIONS_PER_MWD = read_kv(C14_EN, "fissions per MWd")

import model as m  # noqa: E402

# ---- Chapter 24: life, positions, fluxes
LIFE_A = float(data.reg("ch24.concrete_years"))               # 40 a
RATE24 = float(data.reg("ch24.be_replacement_costs")["discount_rate"])   # 0.05
PHI_TH = data.reg("spectra06.phi_th")
F_RATIO = data.reg("spectra06.f_ratio")
POS_NAMES = data.reg("spectra06.positions")
PHI_FAST_G1 = float(data.reg("hrr_anl.flux_leu_bol")[0])      # ANL group 1 (> 5.531 keV), core average
C24L = "companion/ch24/expected/l_concrete.txt"
WATER_RELAX_CM = read_kv(C24L, "relaxation length 1/Sigma_R")    # 10.02 cm
PHI_FAST_EDGE = ho(32, "core.fast_flux_E_above_0p1MeV.core_edge")  # Chapter 32 reads Chapter 24's value
GAPS_CM = data.reg("ch24.water_to_wall_cm")
CONC_DECADE_CM = data.reg("materials24.concrete_attenuation")  # [12, 15]
STEEL = data.reg("ch24.steel_nominal")
NI_XS = data.reg("materials24.ni_thermal")
# materials24.atomic_weights_steel and ch24.alloy_midpoints were read here and never consumed; a read with no
# use is an input the chapter does not have (same fault as the Chapter 35 note above), so they are gone.
# Atomic weights come from the book's own atomic_weight table (inventory.AWT).
RHO_STEEL = float(data.reg("materials24.ss304l")["density"])
RHO_AL = float(data.nuclear()["data_ch23"]["materials"]["Al6061"]["density"]["value"])   # Chapter 23 overlay
RHO_GRAPHITE = float(data.reg("hrr.graphite_density"))
RHO_BE = float(data.reg("materials24.be_density"))
RHO_CONC = float(data.nuclear()["shield_attenuation"]["density_g_cm3"]["concrete"])
NUC = data.nuclear()
XS_CO = NUC["neutron_xs"]["nuclides"]["Co-59"]
SIG_CO, I0_CO = float(XS_CO["sigma_g"]["value"]), float(XS_CO["I_g"]["value"])
SIG_FE54P_MB = float(NUC["dosimetry_ch18"]["sacs_u235_mb"]["Fe-54(n,p)Mn-54"]["value"])   # U-235 fission-spectrum average, Chapter 18 overlay

# Chapter 35's alara_value is NOT read: this chapter has no collective dose and no person-Sv quantity, so a
# read of its alpha would be an input the chapter never uses.  The 0.05 discount rate is Chapter 24's own
# (RATE24 above, be_replacement_costs.discount_rate), read by name together with the 40 a horizon.

# ---- Chapter 59 (concrete activation, owner of the traces and the Eu-152 constants)
C59 = load(59, "common")
M59 = load(59, "model")
M25 = load(25, "model")
M24 = load(24, "model")
C24_BE = "companion/ch24/expected/l_be_chain.txt"
TRC = data.reg("cyc59.concrete_traces")
EU = dict(data.reg("cyc59.eu152"))
EU_HALF_A = C59.library_half_life_s("Eu-152") / YEAR


def half_a(nuc: str) -> float:
    return data.half_life(nuc, "a")


def lam_a(nuc: str) -> float:
    return math.log(2.0) / half_a(nuc)


def lam_s(nuc: str) -> float:
    return lam_a(nuc) / YEAR


def position(idx: int) -> dict:
    return {"phi_th": float(PHI_TH[idx]), "f": float(F_RATIO[idx])}
