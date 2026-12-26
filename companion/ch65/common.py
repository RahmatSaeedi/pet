r"""Chapter 65 shared inputs.

Where each input comes from:
  register group ready65 (A-1280 ... A-1294, tag c): every teaching value of the chapter.
  Chapter 62's critical-path routine and Chapter 64's exact binomial bound are LOADED through
  homayoun.chapters.load (see model.py) and LINKED in the text, never rebuilt.
No code, standard or regulation value is stored or read.  Raw strings only."""
from __future__ import annotations

import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import ROOT, Report  # noqa: E402
import model as m  # noqa: E402

RET = "2026-12-05"
NL = chr(10)


def out(name: str) -> str:
    return f"companion/ch65/expected/{name}.txt"


def A(name: str):
    return data.reg("ready65." + name)


ST = A("stages")
SY = A("systems")
EV = A("evidence")
VA = A("validity")
DM = A("demo")
NW = A("network")
RT = A("retest")
CR = A("crews")
OI = A("oitems")
FL = A("flow")
SE = A("series")
CT = A("criteria")
PN = A("panel")
DC = A("decision")
RP = A("ramp")
MC = A("mc")


class Rep(Report):
    """Report that wraps any over-long prose line at 78 columns instead of raising."""

    def line(self, text: str = ""):
        for part in str(text).split(NL):
            if len(part) > 78:
                for w in textwrap.wrap(part, 78, subsequent_indent="  "):
                    super().line(w)
            else:
                super().line(part)
        return self


def system_tasks(retest_expected: bool = False, with_holds: bool = True, durations=None, slots=None,
                 review_days=None):
    """The commissioning network of A-1285 as CPM tasks (name, d, preds).

    Per system i: pre_i (inspection before commissioning) -> test_i -> rev_i (report review).
    test_i also needs rev_j of every supplier j (the supplier's evidence must be accepted).
    witness_X is a 'wait until day R' activity (a release date as a dummy activity).
    Final: itest needs every rev_i, then irev."""
    # [start: tasks]
    slots = NW["witness_slot_day"] if slots is None else slots
    rev = NW["review_days"] if review_days is None else review_days
    ids = SY["ids"]
    sup = {i: [a for a, b in SY["supplies"] if b == i] for i in ids}
    tasks = []
    for i in ids:
        tasks.append((f"pre_{i}", NW["pre_days"][i], []))
    for i in ids:
        d = NW["test_days"][i] if durations is None else durations[i]
        preds = [f"pre_{i}"] + [f"rev_{j}" for j in sup[i]]
        if with_holds and i in slots:
            preds.append(f"wait_{i}")
        tasks.append((f"test_{i}", d, preds))
        tasks.append((f"rev_{i}", rev[i], [f"test_{i}"]))
    if with_holds:
        for i, day in slots.items():
            tasks.append((f"wait_{i}", day, []))
    revs = [f"rev_{i}" for i in ids]
    tasks.append(("itest", NW["integrated_test_days"], revs))
    tasks.append(("irev", NW["integrated_review_days"], ["itest"]))
    # [end: tasks]
    return tasks
