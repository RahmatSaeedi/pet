"""Chapter 47 shared inputs: register group gt (tag c, A-920 ... A-931) and the
few values read by name from other chapters (Chapter 42 flood level, Chapter 43 site
area, Chapter 44 plug mass) and from the nuclear data file (half-lives)."""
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
    return f"companion/ch47/expected/{name}.txt"


def R(name: str):
    return data.reg("gt." + name)


def hand(ch: int) -> dict:
    p = os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def hnote(ch: int, key: str) -> str:
    v = hand(ch)[key]
    return str(v.get("note", "")) if isinstance(v, dict) else ""


def hnote_num(ch: int, key: str, pattern: str) -> float:
    """A number the producing chapter prints in the NOTE of a key (e.g. its standard error), read by regex."""
    import re
    mt = re.search(pattern, hnote(ch, key))
    if mt is None:
        raise KeyError(f"ch{ch} {key}: no match for {pattern!r} in the note")
    return float(mt.group(1))


def hv(ch: int, key: str) -> float:
    v = hand(ch)[key]
    return float(v["value"] if isinstance(v, dict) else v)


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


def sci(x: float, d: int = 3) -> str:
    """Math-mode scientific notation with dollars."""
    if x == 0:
        return "$0$"
    e = int(math.floor(math.log10(abs(x))))
    a = x / 10 ** e
    return "$" + format(a, f".{d}f") + chr(92) + "times10^{" + str(e) + "}$"
