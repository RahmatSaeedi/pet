"""Chapter 52 shared inputs: register group elec (tag c, A-1020 ... A-1038) and the
values READ BY NAME from other chapters (each read is named where it is used)."""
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
from homayoun.report import ROOT  # noqa: E402
import model as m  # noqa: E402

NL = chr(10)


def out(name: str) -> str:
    return f"companion/ch52/expected/{name}.txt"


def R(name: str):
    return data.reg("elec." + name)


def hand(ch: int) -> dict:
    p = os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def read_key(ch: int, key: str) -> float:
    return float(hand(ch)[key]["value"])


def decay_power_table():
    """Chapter 22's printed table companion/ch22/expected/we1_decay.txt (NOT a published key):
    returns {label: kW} for the '+actinides' basis (D-914a: the book's decay-heat basis)."""
    p = os.path.join(COMP, "ch22", "expected", "we1_decay.txt")
    res = {}
    for line in open(p, encoding="utf-8"):
        mt = re.match(r"^(10 s|1 min|1 h|1 d|1 week)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$", line)
        if mt:
            res[mt.group(1)] = float(mt.group(6))
    return res


GRID = R("grid")
TR = R("transformer")
MOT = R("motors")
CYC = R("cyclotron")
SCN = R("scanner")
CLS = R("classes")
CAB = R("cable")
FTH = R("fault_thermal")
EAR = R("earth")
LGT = R("lightning")
DSL = R("diesel")
UPS = R("ups")
BAT = R("battery")
HAR = R("harmonics")
REL = R("reliability")
SHD = R("shedding")
TML = R("timeline")
CMP = R("campus")

FLOW_M3H = float(data.reg("hrr.coolant_flow"))       # (b) TECDOC-643 G-0
BETA5 = float(data.reg("reliability.common_cause_beta"))  # Ch 5, A-083 (c)
PSA = data.reg("psa.components")                      # Ch 38, A-740 (c)
IE = data.reg("psa.initiating_events")                # Ch 38, A-743 (c)
REC = data.reg("psa.recovery_and_hra")                # Ch 38, A-744 (c)
TESTING = data.reg("psa.testing")                     # Ch 38, A-741 (c)


def pump22() -> dict:
    """Chapter 22's teaching pump (A-422, tag c): head and efficiency."""
    return data.reg("ch22.pump")


def all_loads() -> list[dict]:
    """The register list plus the two loads computed from other chapters' values."""
    p22 = pump22()
    hyd, shaft, elec = m.pump_motor_kW(FLOW_M3H, p22["head_m"], p22["efficiency"], MOT["eta_motor"])
    dec = decay_power_table()["1 h"]
    q_dec = m.decay_pump_flow_m3h(dec, MOT["dT_decay_K"])
    _, _, e_dec = m.pump_motor_kW(q_dec, MOT["head_decay_m"], MOT["eta_pump_decay"], MOT["eta_motor"])
    loads = [dict(L) for L in R("loads")]
    loads.append({"id": "primary_pumps", "fa": "پمپ‌های مدار اول (یک پمپ جای‌گیر)", "P_kW": elec, "pf": MOT["pf_motor"],
                  "df": 1.0, "cls": 4, "kind": "motor"})
    loads.append({"id": "decay_pump", "fa": "پمپ گردش گرمای واپاشی", "P_kW": e_dec, "pf": MOT["pf_motor"],
                  "df": 1.0, "cls": 2, "kind": "motor"})
    return loads


def fa(x, spec=""):
    return format(x, spec).translate(str.maketrans("0123456789.-", "۰۱۲۳۴۵۶۷۸۹٫-"))
