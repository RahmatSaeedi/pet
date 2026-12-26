r"""Chapter 57 shared inputs.

Read BY NAME from their owners (never recomputed here):
  Chapter 32  gammaK.<nuclide> (hand-over), the line lists and the NIST air mu_en table of its overlay,
              and the weekly batch activities printed in companion/ch32/expected/l_i_hotcell.txt.
  Chapter 33  narrow-beam attenuation of lead, lead glass, iron and concrete through its
              make_medium(...).mu(E, kind): kind 'total' is its _no_coherent convention and
              'total_with_coh' is its _total convention (D-943).  This chapter uses the TOTAL.
  Chapter 44  decon.df8_stainless, decon.df8_bare_concrete (hand-over).
  Chapter 51  network.p_cell_Pa, hot.cell_changes_per_s, iodine.DF_bed, chain.DF_stage_with_bypass; register vent51.hotcell airborne_fraction (A-1009).
  Chapter 56  air.use_free_L_min, air.receiver_for_starts_m3 (hand-over; chapter was in a fix round,
              the keys are re-read at the end of the work).
Chapter 57's own teaching values are the register group cell57 (A-1120 ... A-1139, tag c).
Raw strings only."""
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
from homayoun.report import ROOT  # noqa: E402
import model as m  # noqa: E402

RETRIEVED = "2026-12-04"
_H: dict = {}
NL = chr(10)


def ho(chapter: int, key: str) -> float:
    """Value of a hand-over key of another chapter, read by its full name."""
    if chapter not in _H:
        p = os.path.join(ROOT, "companion", f"ch{chapter:02d}", "expected", "handover.json")
        with open(p, encoding="utf-8") as fh:
            _H[chapter] = json.load(fh)
    return float(_H[chapter][key]["value"])


def ho_tag(chapter: int, key: str) -> str:
    ho(chapter, key)
    return _H[chapter][key]["tag"]


def out(name: str) -> str:
    return f"companion/ch57/expected/{name}.txt"


def A(name: str):
    return data.reg("cell57." + name)


def fa(x, spec=""):
    return format(x, spec).translate(str.maketrans("0123456789.-", "۰۱۲۳۴۵۶۷۸۹٫-"))


def printed_col(rel: str, label: str, col: int = 1) -> float:
    """Number in column col (1-based, after the label) of the first line of another chapter's
    expected output that starts with label (a read BY NAME of a printed value)."""
    with open(os.path.join(ROOT, rel), encoding="utf-8") as fh:
        for ln in fh.read().splitlines():
            if ln.startswith(label):
                return float(ln[len(label):].split()[col - 1])
    raise KeyError(f"{label!r} not found in {rel}")


def printed_after(rel: str, anchor: str, label: str, col: int = 1) -> float:
    """Like printed_col, but only on the first line starting with label AFTER the line holding anchor."""
    with open(os.path.join(ROOT, rel), encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    i = next(k for k, ln in enumerate(lines) if anchor in ln)
    for ln in lines[i:]:
        if ln.startswith(label):
            return float(ln[len(label):].split()[col - 1])
    raise KeyError(f"{label!r} not found after {anchor!r} in {rel}")


# ---------------------------------------------------------------- Chapter 32 source data
NUC = data.nuclear()
P32 = NUC["photon32"]["nuclides"]
AIR = NUC["air32"]
E_AIR, MU_AIR = AIR["E_MeV"], AIR["mu_en_rho_cm2_g"]
import numpy as np  # noqa: E402
E_AIR, MU_AIR = np.array(E_AIR), np.array(MU_AIR)

REF = A("reference")
D_OP = REF["d_op_m"]
P_T = REF["P_target_uGy_h"]
E_CUT = REF["E_cut_MeV"]


def GK(n: str) -> float:
    return ho(32, "gammaK." + n)


def T12(n: str) -> float:
    return P32[n]["half_life_s"]


def LAM(n: str) -> float:
    return math.log(2.0) / T12(n)


def weights(n: str):
    w = m.line_weights(P32[n]["lines"], E_AIR, MU_AIR)
    return m.split_weights(w, E_CUT)


BATCH_FILE = "companion/ch32/expected/l_i_hotcell.txt"
BATCH_GBQ = {
    "F-18": printed_col(BATCH_FILE, "F-18 (daily batch, EOB)"),
    "Lu-177": printed_col(BATCH_FILE, "Lu-177 (Ch 5 basis)"),
    "I-131": printed_col(BATCH_FILE, "I-131 (Ch 5 basis)"),
    "Cu-64": printed_col(BATCH_FILE, "Cu-64 (Ch 5 basis)"),
}

# ---------------------------------------------------------------- Chapter 33 attenuation
M33 = load(33, "model")
MED = {k: M33.make_medium(k) for k in ("lead", "lead_glass", "iron", "concrete")}


def mu_total(key: str):
    """mu (1/cm) including coherent scattering: Chapter 33's 'total_with_coh' (the _total convention)."""
    return lambda E: float(MED[key].mu(E, "total_with_coh"))


def mu_nocoh(key: str):
    return lambda E: float(MED[key].mu(E, "total"))


RHO = {k: MED[k].rho for k in MED}
# lead again, with the grid extended down to 50 keV, only to look at the lines the wall calculation drops
MED_LO = M33.Medium("lead", {"Pb": 1.0}, 11.35, e_min=0.05)


def dropped_lines(n: str):
    """[(E_MeV, share)] of the lines between 50 keV and the cut (their share of the unshielded kerma)."""
    w = m.line_weights(P32[n]["lines"], E_AIR, MU_AIR)
    return [(E, x) for E, x in w if 0.05 <= E < E_CUT]

# ---------------------------------------------------------------- own groups
PUZ = A("puzzle")         # geometry of the opening puzzle (A-1601)
KIND = A("kinds")
LINE = A("line")
BOX = A("box")
PEN = A("penetration")
WIN = A("window")
BRN = A("browning")
MAN = A("manipulator")
GLV = A("gloves")
CAIR = A("cellair")
PDM = A("pd_method")      # pressure-decay METHOD constants, owned here (A-1600); Chapter 58 reads them
CD = PDM["Cd"]
SVC = A("services")
FLT = dict(A("filter"))
# the airborne fraction of a handled volatile activity is Chapter 51's (ledger A-1009, tag c): read by name, never restated
AIRBORNE_51 = data.reg("vent51.hotcell")["airborne_fraction"]
FLT["airborne_per_batch"] = AIRBORNE_51
TPT = A("transfer_port")
HAT = A("hatch")
DEC = A("decon")
ACC = A("access")
REL = A("reliability")
CAP = A("capacity")
QUE = A("queue")
CLS = A("classes")

DF_STAINLESS = ho(44, "decon.df8_stainless")
DF_CONCRETE = ho(44, "decon.df8_bare_concrete")
P_CELL_PA = ho(51, "network.p_cell_Pa")
ACH_CELL_S = ho(51, "hot.cell_changes_per_s")
DF_IODINE_BED = ho(51, "iodine.DF_bed")
DF_STAGE = ho(51, "chain.DF_stage_with_bypass")

CH51_HALL = data.reg("vent51.hall")
CH51_CHAIN = data.reg("vent51.chain")
N_LEAK = CH51_HALL["leak_exponent"]                 # Chapter 51 owns the power law (A-1000)
BYPASS = CH51_CHAIN["bypass_fraction"]              # Chapter 51 (A-1012)
ACH_CELL_H = ACH_CELL_S * 3600.0                    # Chapter 51 (A-1009): 60 per hour
P_ATM = data.reg("aux56.ref_conditions")["p_ref_Pa"]  # Chapter 56 (A-1100)
