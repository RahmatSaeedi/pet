"""Chapter 51 shared inputs: register group vent51 (tag c, A-1000 ... A-1019) and the
values read by name from Chapter 32's hand-over (Route A: its published keys)."""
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
from homayoun.report import ROOT  # noqa: E402
import model as m  # noqa: E402

NL = chr(10)


def out(name: str) -> str:
    return f"companion/ch51/expected/{name}.txt"


def R(name: str):
    return data.reg("vent51." + name)


def hand(ch: int) -> dict:
    p = os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def hv(ch: int, key: str) -> float:
    v = hand(ch)[key]
    return float(v["value"] if isinstance(v, dict) else v)


def htag(ch: int, key: str) -> str:
    return str(hand(ch)[key]["tag"])


def half_life_s(name: str) -> float:
    return float(data.half_life(name, "s"))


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


def V() -> dict:
    with open(os.path.join(HERE, "expected", "valid.json"), encoding="utf-8") as fh:
        return json.load(fh)
