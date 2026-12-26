r"""Chapter 58 shared inputs.

Where each input comes from:
  register group rpharm58 (A-1140 ... A-1159, A-1620 ... A-1625, tag c): this chapter's teaching values
  nuclear data (tag a): half-lives of F-18, C-11, Ga-68, Cu-64, Zr-89, Lu-177, I-131
  Chapter 32 hand-over: gammaK.F-18 (tag m there), the air-kerma-rate constant, read by name
  Chapter 34 hand-over: atten.mu_Pb_511keV_total (tag m there), narrow-beam, read by name
  Chapter 51 hand-over: we.room_recovery_s (tag m there), read by name and never recomputed
  Chapter 30 hand-over: assay.dc.U_rel and the timing term, read by name
Raw strings only."""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import ROOT  # noqa: E402
import model as m  # noqa: E402

NL = chr(10)
RET = "2026-12-24"


def out(name: str) -> str:
    return f"companion/ch58/expected/{name}.txt"


def A(name: str):
    return data.reg("rpharm58." + name)


def hand(ch: int) -> dict:
    p = os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        d = json.load(fh)
    if len(d) == 1 and isinstance(next(iter(d.values())), dict) and "value" not in next(iter(d.values())):
        d = next(iter(d.values()))
    return d


def hv(ch: int, key: str) -> float:
    v = hand(ch)[key]
    return float(v["value"] if isinstance(v, dict) else v)


def htag(ch: int, key: str) -> str:
    return str(hand(ch)[key]["tag"])


def half_life_s(name: str) -> float:
    return float(data.half_life(name, "s"))


def lam(name: str) -> float:
    """Decay constant in 1/min (tag a: half-life from the book's nuclear data)."""
    return m.lam_per_min(half_life_s(name))


PRODUCTS = ["C-11", "Ga-68", "F-18", "Cu-64", "Zr-89", "Lu-177", "I-131"]
NUC_FA = {"C-11": r"$^{11}\mathrm{C}$", "Ga-68": r"$^{68}\mathrm{Ga}$", "F-18": r"$^{18}\mathrm{F}$",
          "Cu-64": r"$^{64}\mathrm{Cu}$", "Zr-89": r"$^{89}\mathrm{Zr}$",
          "Lu-177": r"$^{177}\mathrm{Lu}$", "I-131": r"$^{131}\mathrm{I}$"}

LAM_F = lam("F-18")
TL = A("timeline")
QC = A("qc_tasks")
ROOMS = A("rooms")
PEO = A("people")
INT = A("interventions")
EXP = A("exposure")
ISO = dict(A("isolator_test"))
# method constants of the pressure-decay test (temperature drift, discharge coefficient): owned by
# Chapter 57 (register group cell57.pd_method, A-1600, tag c), read by name; this chapter keeps its own
# volume, pressure, hold and resolution
PDM = data.reg("cell57.pd_method")
ISO["dT_K"] = float(PDM["dT_K"])
ISO["Cd"] = float(PDM["Cd"])
CLN = A("cleaning")
FLT = A("filter")
STE = A("sterility")
MON = A("monitoring")
FRM = A("frame")
QUA = A("qualification")
REC = A("records")
QCC = A("qc_count")
LBG = A("lab_bg")
REL = A("release")
CAP = A("capacity")
DSP = A("dispense")
EXC = A("excursion")
BL = A("batch_line")
SET = A("settling")
POR = A("pore")
IMI = A("imitation")
SIZ = A("contamination_size")

GAMMA_F18 = hv(32, "gammaK.F-18")                 # uGy m2/(MBq h), Chapter 32, tag m there
MU_PB = hv(34, "atten.mu_Pb_511keV_total")         # 1/cm, Chapter 34, tag m there (narrow beam)
REC_S = hv(51, "we.room_recovery_s")               # s, Chapter 51 worked example 51-4, tag m there
DC_U = hv(30, "assay.dc.U_rel")                    # relative expanded uncertainty, Chapter 30


# ---- the running batch: activity (MBq) at the end of each stage, counted from the end of bombardment
YDC = BL["practical_yield"] / m.surv(BL["stage_min"][1], LAM_F)      # yield without the decay


def batch_activity(t_min: float) -> float:
    """MBq of the running batch at t_min after end of bombardment (yield applied after synthesis)."""
    done = t_min >= BL["stage_min"][0] + BL["stage_min"][1] - 1e-9
    return BL["A_eob_MBq"] * m.surv(t_min, LAM_F) * (YDC if done else 1.0)


T_DISP = sum(BL["stage_min"][:3])                 # end of dispensing, min after end of bombardment
T_DOOR = sum(BL["stage_min"])


def tasks_dict():
    return {t[0]: (t[1], t[2], t[3], list(t[4])) for t in QC["tasks"]}


CAPQ = {"op": 1, "chrom": 1, "gc": 1, "reader": 1, "dc": 1}


def publish(**values) -> None:
    """Merge UNROUNDED comparison values into expected/valid.json (D-945)."""
    path = os.path.join(HERE, "expected", "valid.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cur = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            cur = json.load(fh)
    cur.update({k: float(v) for k, v in values.items()})
    with open(path, "w", encoding="utf-8", newline=NL) as fh:
        json.dump(cur, fh, indent=1, sort_keys=True)
        fh.write(NL)
