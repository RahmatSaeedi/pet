"""Chapter 45 shared inputs: register group st (tag c, A-880 ... A-893) and the
values read BY NAME from other chapters (Ch 42 peak ground acceleration and the
seismic hazard results, Ch 41 failure-frequency ratio)."""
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
from homayoun.report import ROOT  # noqa: E402
import model as m  # noqa: E402

NL = chr(10)
CACHE = os.path.join(HERE, "_cache")
os.makedirs(CACHE, exist_ok=True)
G = m.G


def out(name: str) -> str:
    return f"companion/ch45/expected/{name}.txt"


def R(name: str):
    return data.reg("st." + name)


def hand(ch: int) -> dict:
    p = os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def hv(ch: int, key: str) -> float:
    v = hand(ch)[key]
    return float(v["value"] if isinstance(v, dict) else v)


PGA_G = hv(42, "seismic.pga_2475_a")      # Chapter 42, tag m, in g


def motion(scale_g: float = None, seed: int = None, key: str = "ground_motion"):
    p = dict(R(key))
    a = (PGA_G if scale_g is None else scale_g) * G
    t, acc = m.synth_motion(p, a, seed)
    return t, acc, p["dt_s"]


def bldg3():
    b = R("bldg3")
    M, K = m.shear_matrices(b["m_kg"], b["k_N_m"])
    return M, K


def floor_acc(acc, dt, scale=1.0, zeta=0.05):
    """Absolute floor accelerations (rows: floors 1..3) of the three-storey
    building by exact modal superposition; `scale` multiplies all frequencies."""
    M, K = bldg3()
    w, ph = m.modes(M, K * scale ** 2)
    Gam, _ = m.participation(M, ph)
    out_ = np.zeros((3, len(acc)))
    for i in range(3):
        u, v = m.sdof_history(acc, dt, w[i], zeta)
        ab = -(2.0 * zeta * w[i] * v + w[i] ** 2 * u)
        for j in range(3):
            out_[j] += Gam[i] * ph[j, i] * ab
    return out_


def isrs(acc, dt, freqs, zeta):
    """Peak absolute acceleration (m/s2) of oscillators at `freqs` (Hz)."""
    return np.array([m.sdof_peaks(acc, dt, 2.0 * math.pi * f, zeta)[2] for f in freqs])


def sci(x: float, d: int = 3) -> str:
    """Math-mode scientific notation with dollars."""
    if x == 0:
        return "$0$"
    e = int(math.floor(math.log10(abs(x))))
    a = x / 10 ** e
    return "$" + format(a, f".{d}f") + chr(92) + "times10^{" + str(e) + "}$"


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
