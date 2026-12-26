r"""Chapter 60 shared inputs.

Routes, each named where used:
  Route A  hand-over keys of OTHER chapters read by name (ho): Chapter 32 (air-kerma-rate constants),
           34 (patient dose per visit, barrier thickness), 35 (technologist dose per patient),
           57 (cell availability).
  Route B  register rows of other chapters read by name (data.reg): pet.* and pet_protocol.* (Chapters 1,
           2), epi.* and epi_benchmarks.* and tracer_menu.* (IAEA HHS No. 11 anchors, EANM uptake
           range), ch34.uptake_room (the six rooms Chapter 34 assumed), ch43.* (pressure step A-847,
           campus space programme, patients per day), vent51.we51 (air-change example A-1019),
           elec.* (scanner load, load classes, scanner UPS example).
  Route C  evaluated nuclear data of the book (half-life of F-18).
Chapter 60's own teaching values are the register group pet60 (A-1180 ... A-1194, tag c).
Raw strings only."""
from __future__ import annotations

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
from homayoun import data  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402
import model as m  # noqa: E402

RETRIEVED = "2026-12-04"
_H: dict = {}


def ho(chapter: int, key: str) -> float:
    if chapter not in _H:
        p = os.path.join(ROOT, "companion", f"ch{chapter:02d}", "expected", "handover.json")
        with open(p, encoding="utf-8") as fh:
            _H[chapter] = json.load(fh)
    return float(_H[chapter][key]["value"])


def A(name: str):
    return data.reg("pet60." + name)


def out(name: str) -> str:
    return f"companion/ch60/expected/{name}.txt"


def save(report, name: str) -> None:
    """Write an expected/ file only when the CALLING module is run as a program, so that an import of
    a program (by a test or a sibling) never rewrites the book (D-1031(d))."""
    import inspect
    if inspect.currentframe().f_back.f_globals.get("__name__") == "__main__":
        report.save(out(name))


# ---- read by name from the book's register (never restated)
PET_SCANNERS = data.reg("pet.scanners")
PET_SCANNERS_X = data.reg("pet.scanners_expansion")
DAY_H = data.reg("pet.day_hours")
AVAIL = data.reg("pet.availability")
SLOT_REG = data.reg("pet.slot_min")
CANCEL = data.reg("pet.cancellation_rate")
TECHS = data.reg("pet.technologists")
PER_TECH = data.reg("pet.patients_per_technologist")
ACQ = data.reg("pet_protocol.safov_acq_min")
OVERHEAD = data.reg("pet_protocol.overhead_min")
UPTAKE = data.reg("pet_protocol.windows_min")["F-18"][0]
WINDOW = data.reg("tracer_menu.fdg_uptake_range_min")
IAEA_PLACES = data.reg("epi_benchmarks.iaea_uptake_places_per_scanner")
IAEA_SCANS = data.reg("epi.scans_per_scanner")
IAEA_PER_MILLION = data.reg("epi.scanners_per_million")
OECD = data.reg("epi.oecd_exams_per_1000")
C34 = data.reg("ch34.uptake_room")
C34_OCC = data.reg("ch34.occupancy")
C43_SPACE = data.reg("ch43.space_programme")
C43_EXP = data.reg("ch43.expansion_costs")
C43_CASC = data.reg("ch43.pressure_cascade")
C43_DEM = data.reg("ch43.demand_scenarios")
V51 = data.reg("vent51.we51")
E52_SCN = data.reg("elec.scanner")
E52_CLS = data.reg("elec.classes")
E52_LOADS = data.reg("elec.loads")
V51_OPEN = data.reg("vent51.opening")
E52_WE5 = data.reg("elec.we_inputs")["we5"]
C35_WF = data.reg("ch35.workflow")

# ---- this chapter's inputs
RT = A("room_times")
VAR = A("variability")
DES = A("des_basis")
LAF = A("lafov")
AREAS = A("room_areas")
AF = A("area_factors")
STF = A("staffing")
REL = A("reliability")
ACC = A("access")
SVC = A("services")
DATAV = A("data_volume")
LAY = A("layouts")
HOT = A("hot_lab")
EXP = A("expansion")
PUZ = A("puzzle")

NU = data.nuclear()
HL_F18_MIN = data.half_life("F-18", "min")


def base_params(**kw) -> dict:
    """The DES parameter set; the booked slots per scanner are the whole number of slots of the day."""
    slot = m.slot_min(ACQ, OVERHEAD)
    npd = int(math.floor(m.patients_per_scanner_day(DAY_H, AVAIL, slot)))
    P = dict(n_scanners=PET_SCANNERS, n_per_scanner=npd, acq=float(ACQ), overhead=float(OVERHEAD),
             prep=RT["prep_min"], inject=RT["inject_min"], clean=RT["clean_min"], uptake=float(UPTAKE),
             stagger=bool(DES["stagger"]), lateness_sd=VAR["lateness_sd_min"], overhead_cv=VAR["overhead_cv"],
             acq_cv=VAR["acq_cv"], no_show=CANCEL, window=tuple(WINDOW), day_min=DAY_H * 60.0)
    P["lead"] = P["prep"] + P["inject"] + P["uptake"]
    P["interval"] = P["acq"] + P["overhead"]
    P.update(kw)
    return P


def pm(p: dict) -> dict:
    return p


def pct(x: float, d: int = 1) -> str:
    return f"{100.0 * x:.{d}f} %"
