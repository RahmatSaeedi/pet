"""Chapter 53 shared inputs, read from the register group `ictl`
(data/register.d/ch53.yml, tag c, A-1040 ... A-1047) and from other chapters
by name. Nothing is typed here that the register or another chapter holds."""
from __future__ import annotations

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402

ROOT = os.path.dirname(COMP)
NL = chr(10)


def out(name: str) -> str:
    return f"companion/ch53/expected/{name}.txt"


CH = data.reg("ictl.channel")
TST = data.reg("ictl.testing")
CCF = data.reg("ictl.ccf")
SP = data.reg("ictl.setpoint")
RESP = data.reg("ictl.response")
SW = data.reg("ictl.software")
DS = data.reg("ictl.data_system")
GV = data.reg("ictl.governance")

LAM_S = CH["lam_safe_per_h"]
LAM_DD = CH["lam_dd_per_h"]
LAM_DU = CH["lam_du_per_h"]
LAM_D = LAM_DD + LAM_DU
T_PROOF = TST["t_proof_h"]
T_TEST = TST["t_test_h"]
MTTR = TST["mttr_h"]
BETA = float(data.reg("reliability.common_cause_beta"))     # Chapter 5, tag c
BETA_S = CCF["beta_spurious"]
HOURS_PER_YEAR = 8766.0           # 365.25 d x 24 h, a unit conversion


def read_json(rel: str):
    with open(os.path.join(ROOT, rel), encoding="utf-8") as fh:
        return json.load(fh)


def ch38():
    return read_json("companion/ch38/expected/handover.json")


def ch37():
    return read_json("companion/ch37/expected/handover.json")


def publish(**values) -> None:
    """Merge UNROUNDED comparison values into expected/valid.json (read by the
    generated validation table, never the rounded printed text)."""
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
