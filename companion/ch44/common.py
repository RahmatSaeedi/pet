"""Chapter 44 shared inputs: register group hf (A-860 ... A-876; tag c, body sizes tag b) and the
few values read by name from other chapters (Ch 32 air-kerma constant, Ch 34
vault concrete thickness, NIST densities of the nuclear data file, half-lives)."""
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
    return f"companion/ch44/expected/{name}.txt"


def R(name: str):
    return data.reg("hf." + name)


def hand(ch: int) -> dict:
    p = os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def hv(ch: int, key: str) -> float:
    v = hand(ch)[key]
    return float(v["value"] if isinstance(v, dict) else v)


def density(name: str) -> float:
    return float(data.nuclear()["shield_attenuation"]["density_g_cm3"][name])


def sci(x: float, d: int = 3) -> str:
    """Math-mode scientific notation with dollars."""
    if x == 0:
        return "$0$"
    e = int(math.floor(math.log10(abs(x))))
    a = x / 10 ** e
    return "$" + format(a, f".{d}f") + chr(92) + "times10^{" + str(e) + "}$"


def publish(**values) -> None:
    """Merge UNROUNDED comparison values into expected/valid.json (D-945: the
    validation table reads this file, never the printed, rounded text)."""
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


def V(name: str) -> float:
    """One unrounded value written by publish()."""
    with open(os.path.join(HERE, "expected", "valid.json"), encoding="utf-8") as fh:
        return json.load(fh)[name]


def wrapped_report():
    """A Report whose long lines are folded at 78 columns instead of refused."""
    import textwrap
    from homayoun.report import Report

    class Wrapped(Report):
        def line(self, text=""):
            for part in textwrap.wrap(text, 78, subsequent_indent="      ", replace_whitespace=False,
                                      drop_whitespace=True) or [""]:
                super().line(part)

        def kv(self, key, val, spec="", unit=""):
            v = format(val, spec) if spec else str(val)
            self.line(f"{key}: {v} {unit}".rstrip())
    return Wrapped()
