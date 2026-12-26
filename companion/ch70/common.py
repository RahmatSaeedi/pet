r"""Chapter 70 shared inputs: numbers of the eleven design studios, read BY NAME from their printed outputs and hand-overs.

A name that is missing, or that is found on more than one line, stops the program: nothing is replaced by a default.
Register group cdr70 (A-1380 ... A-1385, tag c): the teaching inputs of this chapter's own small models.
SHEETS is the list of every number a sheet or the last page prints; `rerun.py` reads the same list in a copy of the
project in which one input has been changed.  Raw strings only."""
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
from homayoun.report import ROOT, Report  # noqa: E402,F401
import model as m  # noqa: E402

RET = "2026-12-25"
NL = chr(10)
F18 = data.half_life("F-18", "min")
STUDIO_CH = {1: 5, 2: 18, 3: 24, 4: 31, 5: 35, 6: 40, 7: 44, 8: 47, 9: 56, 10: 61, 11: 69}
NUM = re.compile(r"(?<![A-Za-z0-9_])[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?")


GAP = re.compile(r"  |[ ]?[.]{2}|:")          # what must follow a line name: a gap, a dotted leader or a colon


def out(name: str) -> str:
    return f"companion/ch70/expected/{name}.txt"


def A(name: str):
    return data.reg("cdr70." + name)


def _lines(ch: int, name: str, root: str = ROOT) -> list:
    with open(os.path.join(root, "companion", f"ch{ch:02d}", "expected", name + ".txt"), encoding="utf-8") as fh:
        return fh.read().split(NL)


def pick(ch: int, name: str, start: str, n: int = 0, root: str = ROOT) -> float:
    """The n-th number after `start` on the one printed line that begins with `start`."""
    hit = [ln.strip()[len(start):] for ln in _lines(ch, name, root)
           if ln.strip().startswith(start) and GAP.match(ln.strip()[len(start):])]
    if len(hit) != 1:
        raise KeyError(f"ch{ch:02d}/{name}.txt: {start!r} found {len(hit)} times, wanted once")
    nums = NUM.findall(hit[0])
    if len(nums) <= n:
        raise KeyError(f"ch{ch:02d}/{name}.txt: {start!r} has {len(nums)} numbers, wanted number {n + 1}")
    return float(nums[n])


def ho(ch: int, key: str, root: str = ROOT) -> float:
    with open(os.path.join(root, "companion", f"ch{ch:02d}", "expected", "handover.json"), encoding="utf-8") as fh:
        return float(json.load(fh)[key]["value"])


# key: (section, chapter, printed output, start of the line, which number, unit)
S = {
    # 1 need and choice
    "need": (1, 5, "ds1", "need", 0, "scans/a"),
    "fdg": (1, 5, "ds1", "fdg", 0, "doses/a"),
    "even": (1, 5, "ds1", "d_star", 0, "doses/a"),
    "score_a": (1, 5, "ds1", "totals", 0, "-"),
    "score_b": (1, 5, "ds1", "totals", 1, "-"),
    "score_c": (1, 5, "ds1", "totals", 2, "-"),
    # 2 physics
    "hot_cycle": (2, 18, "ds2_cycle", "full-power days per cycle", 1, "d"),
    "excess": (2, 18, "ds2_budget", "excess, cold clean (20 C, no Xe)", 0, "pcm"),
    "pcm_day": (2, 18, "ds2_budget", "burnup loss rate", 0, "pcm/d"),
    "k_low": (2, 18, "ds2_cycle", "days: lowest, highest, ratio", 0, "d"),
    "k_high": (2, 18, "ds2_cycle", "days: lowest, highest, ratio", 1, "d"),
    "rho_need": (2, 18, "ds2_confidence", "rho needed for +-5 days (Ch 15)", 0, "pcm"),
    # 3 heat
    "wall_spec": (3, 24, "ds3_flow", "wall, C", 0, "C"),
    "wall": (3, 24, "ds3_flow", "wall, C", 1, "C"),
    "onb": (3, 24, "ds3_flow", "ONB power ratio", 1, "-"),
    "te_watt": (3, 24, "ds3_decay", "power P of target + wall", 0, "W"),
    "te_melt": (3, 24, "ds3_decay", "no cooling: centre reaches 733 C at", 0, "s"),
    # 4 production
    "door4": (4, 31, "ds4_prod", "F-18 at dispatch 11:30, GBq", 0, "GBq"),
    "chain4": (4, 31, "ds4_prod", "factor of the whole chain", 0, "-"),
    "eob4": (4, 31, "ds4_prod", "F-18 at end of bombardment, GBq", 0, "GBq"),
    "sat4": (4, 31, "ds4_prod", "Ch 29: A_sat, GBq", 0, "GBq"),
    "gap4": (4, 31, "ds4_prod", "wait between campus 2 and hospitals, min", 0, "min"),
    "overlap6": (4, 31, "ds4_prod", "overlap with campus 2, min", 0, "min"),
    "lu4": (4, 31, "ds4_prod", "real: delivery, GBq", 0, "GBq"),
    # 5 radiation protection
    "bare5": (5, 35, "ds5_dose", "bare: per patient (uGy)", 0, "uGy"),
    "bare5y": (5, 35, "handover", "dose.workflow.technologist_annual.unshielded", 0, "mSv/a"),
    "dose5": (5, 35, "handover", "dose.workflow.technologist_annual.three_measures", 0, "mSv/a"),
    "all5p": (5, 35, "ds5_dose", "all: per patient (uGy)", 0, "uGy"),
    "dose5m": (5, 35, "ds5_dose", "three measures with that rate at the patient (mSv)", 0, "mSv/a"),
    "office5": (5, 35, "ds5_barrier", "dose over goal behind 14 sheets", 0, "-"),
    "office5b": (5, 35, "ds5_barrier", "14 sheets with body", 0, "-"),
    "slope5": (5, 35, "ds5_barrier", "mm per unit ln(dose)", 0, "mm"),
    "lead5": (5, 35, "ds5_barrier", "archer (mm)", 0, "mm"),
    "times5": (5, 35, "ds5_dose", "patient this much stronger gives 3 mSv", 0, "-"),
    # 6 safety file
    "pool_d": (6, 40, "ds6_analysis", "nothing", 0, "d"),
    "claim_d": (6, 40, "ds6_analysis", "claimed: not earlier than", 0, "d"),
    "no_rods_h": (6, 40, "ds6_analysis", "full power, no shutdown", 0, "h"),
    # 7 site
    "lead7": (7, 44, "ds7_site", "0.00", 1, "-"),
    "pga7": (7, 44, "ds7_cdr", "cell          pga", 0, "g"),
    "pga7flip": (7, 44, "ds7_cdr", "cell          pga", 1, "g"),
    "flood7": (7, 44, "ds7_cdr", "cell      w_flood", 1, "-"),
    # 8 structures
    "a_A": (8, 47, "ds8_cdr", "a", 1, "g"),
    "buoy": (8, 47, "ds8_cdr", "f_both", 0, "-"),
    "wet8": (8, 47, "ds8_cdr", "wet", 0, "MPa"),
    # 9 systems
    "air_long": (9, 56, "ds9_night", "air, listed", 1, "min"),
    "air_short": (9, 56, "ds9_night", "air, start 6, all", 1, "min"),
    # 10 production and clinic
    "eob10": (10, 61, "ds10_day", "sum at the door; at end of bombardment", 1, "GBq"),
    "beam10": (10, 61, "ds10_day", "current; saturation; beam time", 2, "min"),
    "over58": (10, 61, "ds10_day", "more than Chapter 58's 45.5", 0, "%"),
    "lost10": (10, 61, "ds10_day", "10 min, tests", 1, "appointments"),
    # 11 delivery
    "install": (11, 69, "ds11_plan", "promised day of Chapter 69 (80 per cent, independent durations)", 0, "d"),
    "ready_mean": (11, 69, "ds11_plan", "ready", 0, "d"),
    "ready80": (11, 69, "ds11_plan", "ready", 3, "d"),
    "budget": (11, 69, "ds11_plan", "budget of Chapter 69 (base + contingency at 80 per cent)", 0, "Mcu"),
}


# the last page: one number for each of the eleven sections, in order
LAST = ["need", "hot_cycle", "wall", "gap4", "dose5", "claim_d", "lead7", "buoy", "air_short", "lost10", "install"]


def value(key: str, root: str = ROOT) -> float:
    _, ch, name, start, n, _ = S[key]
    return ho(ch, start, root) if name == "handover" else pick(ch, name, start, n, root)


def all_values(root: str = ROOT) -> dict:
    out = {k: value(k, root) for k in S}
    hit = [ln for ln in _lines(31, "ds4_prod", root) if ln.startswith("campus 2:")]
    if len(hit) != 1:
        raise KeyError("ch31/ds4_prod.txt: campus 2")
    out["campus2"] = float(NUM.findall(hit[0].split("GBq,")[1])[0])       # beam minutes of the second campus batch
    return out


class Rep(Report):
    """Report that wraps any over-long prose line at 78 columns instead of raising."""

    def line(self, text: str = ""):
        for part in str(text).split(NL):
            for w in (textwrap.wrap(part, 78, subsequent_indent="  ") if len(part) > 78 else [part]):
                super().line(w)
        return self
