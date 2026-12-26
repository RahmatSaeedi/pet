r"""Chapter 73 shared inputs.  Nothing below is a patient, a clinical figure or a measurement.

  register group acc73 (A-1440, A-1442 ... A-1449, tag c): this chapter's teaching values
  read by name from other chapters, never repeated: pet.*, campus.* and the need by indication (Chapter 1),
  route.*, hospitals.*, reliability.* (Chapter 5), slots lost to scanner downtime (Chapter 60)
Raw strings only."""
from __future__ import annotations

import json
import os
import re
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import ROOT, Report  # noqa: E402
import model as m  # noqa: E402

NL = chr(10)
RET = "2026-12-24"


def out(name: str) -> str:
    return f"companion/ch73/expected/{name}.txt"


def A(name: str):
    return data.reg("acc73." + name)


PZ, DI, RO, CA = A("puzzle"), A("districts"), A("roads"), A("causes")
CH, PR, ITS, DID, RE = A("chain"), A("privacy"), A("its"), A("did"), A("records")

WORK_DAYS = int(data.reg("campus.work_days"))
POP = float(data.reg("campus.catchment_population"))
SPEED = float(data.reg("route.road_speed_kmh"))
OVERFILL = [float(x) for x in data.reg("route.overfill_limits")]
PROC = data.reg("route.process_to_dispatch_min")
WAIT_INJ = float(data.reg("hospitals.first_injection_after_arrival_min"))
HOSP = {k: data.reg(f"hospitals.h_{k}") for k in ("a", "b", "c")}      # [km, travel min, patients per day]
AVAIL5 = data.reg("reliability.daily_availability")
BETA = float(data.reg("reliability.diverse_beta"))
NO_SHOW = float(data.reg("pet.cancellation_rate"))
SCANNERS = int(data.reg("pet.scanners"))
T_F18 = data.half_life("F-18") / 60.0                                  # min


def other(chapter: int, key: str):
    with open(os.path.join(ROOT, "companion", f"ch{chapter}", "expected", "handover.json"), encoding="utf-8") as fh:
        return json.load(fh)[key]["value"]


LOST60 = other(60, "avail.suite.lost_patients_per_year.time_based_pm")  # 82 slots a year
_M1, _IN1 = load(1, "model"), load(1, "inputs")
NEED_FDG = sum(v for _, v in _M1.epi_scans(POP, _IN1.fdg_indications()))


class Rep(Report):
    """Report that wraps an over-long prose line instead of raising."""

    def line(self, text: str = ""):
        for part in str(text).split(NL):
            if len(part) > 78:
                for w in textwrap.wrap(part, 78, subsequent_indent="  "):
                    super().line(w)
            else:
                super().line(part)
        return self
