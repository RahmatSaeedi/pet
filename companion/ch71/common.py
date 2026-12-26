r"""Chapter 71 shared inputs.  Every number the comparison COMPARES is read BY NAME from its owner chapter.

Where each input comes from (nothing below is restated as a literal):
  register group mcda, costs, reliability, ram, ahp, mcda_uncertainty, supply_market (Chapter 5, A-083 ... A-094)
  Chapter 5 programs: we3_mcda (scores), we2_reliability, we5_lcod, ds1 (volume bases), we7_route_record (routes)
  Chapter 41: ch41.estimate_class (A-813, tag b, a secondary summary; U-403 open)
  Chapter 43: ch43.expansion_costs (margin per exam)
  Chapter 62: chain.* keys; Chapter 66: chain, schedule, staff keys and register ops66
  Chapter 26: capacity.Lu-177.* ; Chapter 69: money.*, fcr.* keys and register econ69.fcr
  register group opt71 (A-1400 ... A-1406): this chapter's own rules and grids (tag c)
Raw strings only."""
from __future__ import annotations

import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import ROOT  # noqa: E402
import model as m  # noqa: E402

NL = chr(10)
RET = "2026-12-05"
WRITE = False   # a program sets c.WRITE = (__name__ == "__main__"): an import must not rewrite the book
READS: dict = {}   # every key read by name, with its owner chapter (the hand-back list)


def out(name: str) -> str:
    return f"companion/ch71/expected/{name}.txt"


def A(name: str):
    return data.reg("opt71." + name)


def _read_json(ch: int):
    with open(os.path.join(ROOT, "companion", f"ch{ch:02d}", "expected", "handover.json"), encoding="utf-8") as fh:
        return json.load(fh)


_HO = {ch: _read_json(ch) for ch in (26, 43, 59, 62, 66, 67, 68, 69)}


def ho(ch: int, key: str) -> float:
    """One published key of another chapter, by name; recorded in READS."""
    READS[f"ch{ch}.{key}"] = ch
    return float(_HO[ch][key]["value"])


def ho_tag(ch: int, key: str) -> str:
    return _HO[ch][key]["tag"]


# ---- Chapter 5: the three options, the seven criteria, the weights, the judged scores
M5 = load(5, "model")
C5 = load(5, "common")
W2 = load(5, "we2_reliability")
W3 = load(5, "we3_mcda")
W5 = load(5, "we5_lcod")
DS1 = load(5, "ds1")
R7 = load(5, "we7_route_record")

OPTIONS = list(data.reg("mcda.options"))
NAMES = ["A", "B", "C"]
CRIT = list(data.reg("mcda.criteria"))
W_BASE = list(data.reg("mcda.weights"))
HALF = float(data.reg("mcda_uncertainty.judged_score_halfwidth"))
CONC = float(data.reg("mcda_uncertainty.dirichlet_concentration"))
COSTS = {k: data.reg("costs." + k) for k in ("capex_M", "fixed_opex_M", "variable_per_dose", "lifetime_a")}
RATE5 = float(data.reg("costs.discount_rate"))
PET_SHARE5 = float(data.reg("costs.reactor_share_for_pet"))
AVAIL = data.reg("reliability.daily_availability")
BETA = float(data.reg("reliability.common_cause_beta"))
WORK_DAYS = int(data.reg("campus.work_days"))
SUPPLIER_WEEK = float(data.reg("supply_market.supplier_week_availability"))
REACTOR_WEEK = float(AVAIL["research_reactor_week"])

# ---- the three project rates, each named by the chapter that owns it, NEVER averaged (Chapter 69, A-1365)
RT = data.reg("econ69.rates")
RATES = {"ch68": float(RT["low"]), "ch43": float(RT["mid"]), "ch5": float(RT["high"])}
assert abs(RATES["ch5"] - RATE5) < 1e-12   # the Chapter 5 rate IS Chapter 5's own register rate

# ---- Chapter 41's estimate-class table, looked up BY CLASS NUMBER (never by list position)
EC41 = data.reg("ch41.estimate_class")


def band(class_no: int):
    i = list(EC41["classes"]).index(class_no)
    return EC41["low_pct"][i] / 100.0, EC41["high_pct"][i] / 100.0


# ---- Chapter 69's register: reactor full-cost inputs and the therapy keys
FCR = data.reg("econ69.fcr")
CAM = data.reg("econ69.campus")
C43X = data.reg("ch43.expansion_costs")
MARGIN43 = float(C43X["margin_per_exam"])

# ---- demand bases (Chapter 5 DS-I reads Chapter 1): the three volumes the comparison names
def _in_chapter(ch: int, fn):
    """Call a function of another chapter whose OWN modules import `common` and `model` lazily: those plain
    names must point at that chapter's files for the length of the call (homayoun.chapters.load only protects
    the import itself)."""
    folder = os.path.join(COMP, f"ch{ch:02d}")
    saved = {k: sys.modules.get(k) for k in ("common", "model", "inputs")}
    sys.path.insert(0, folder)
    sys.modules["common"] = load(ch, "common")
    sys.modules["model"] = load(ch, "model")
    try:
        return fn()
    finally:
        sys.path.remove(folder)
        for k, v in saved.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v


_D = _in_chapter(5, DS1.solve)
VOLUMES = {"catchment": float(_D["fdg"]), "reach": float(_D["reach"]), "network_y10": float(_D["net90"])}
BREAKEVEN5 = float(_D["d_star"])
NEED_ALL = float(_D["need"])
# Chapter 1's opening fleet capacity and need (printed, read by label from its program output)


def read_kv(rel_path: str, key: str, nth: int = 1, strip: bool = False) -> float:
    """The number after the dotted leader of the nth line starting with `key` in another chapter's output
    (strip=True ignores the line's leading blanks, for the indented lines of a printed block)."""
    seen = 0
    with open(os.path.join(ROOT, rel_path), encoding="utf-8") as fh:
        for line in fh:
            if (line.lstrip() if strip else line).startswith(key):
                mt = re.search(r"\.{2,}\s*([-+0-9.eE]+)", (line.lstrip() if strip else line)[len(key):])
                if mt:
                    seen += 1
                    if seen == nth:
                        READS[f"{rel_path}:{key}"] = 0
                        return float(mt.group(1))
    raise KeyError(f"{key!r} (occurrence {nth}) not found in {rel_path}")


# Chapter 1's we1_demand.txt has TWO lines starting "scans per year": :22 is the opening fleet capacity (4500, the one wanted
# here) and :27 lists three scenario capacities (6000 / 12000 / 15000). The value is the FIRST match; checks.py asserts 4500
# so that a re-ordering of Chapter 1's output is loud. The NEED (5014.5) comes from Chapter 5's DS-I, not from Chapter 1's file.
FLEET_CAP = read_kv("companion/ch01/expected/we1_demand.txt", "scans per year")
C69_WHOLE_REACTOR_PER_DOSE = read_kv("companion/ch69/expected/we1.txt", "C with the whole reactor on FDG, at 0.08")


def publish(**values) -> None:
    """Merge UNROUNDED comparison values into expected/valid.json (D-945); an import writes nothing."""
    if not WRITE:
        return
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
