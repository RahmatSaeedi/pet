r"""Chapter 69 shared inputs.

Where each input comes from:
  register group econ69 (A-1360 ... A-1375, tag c; one entry tag b): this chapter's teaching values
  register group costs (Chapter 5, A-085): capex, fixed opex, variable cost, life and rate 0.08 of its three options
  register group ch43 (Chapter 43): dose activity at injection and margin per exam, rate 0.07
  Chapter 62: the chain network (procure62.chain), its Monte Carlo seed, mean and the criticality table
  Chapter 66: the age-replacement cost ratio and Weibull shape (read by name), spares keys
  Chapter 68: the fund keys (rate 0.05)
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


def out(name: str) -> str:
    return f"companion/ch69/expected/{name}.txt"


def A(name: str):
    return data.reg("econ69." + name)


CBS = A("cbs")
SCL = A("scale")
UNC = A("uncertainty")
RSK = A("risks")
RT = A("rates")
CAM = A("campus")
TOR = A("tornado")
FCR = A("fcr")
NEA = A("nea_example")
MNT = A("maintenance")
SCH = A("schedule")
DLY = A("delay")
STG = A("staged")
LAT = A("lattice")
WI = A("we_inputs")

# ---- the five estimate classes are CHAPTER 41's table, read by name, never retyped here.
# ch41.estimate_class is ledger A-813, tag b: a SECONDARY summary of AACE RP 18R-97 was read,
# the recommended practice itself was not, and other summaries disagree at the class-5 and
# class-1 ends (Chapter 41's open item U-403). Chapter 41 owns the table (D-942); this chapter
# adds only the ONE thing Chapter 41 does not state, the two-sided interval the band is read as
# (A-1361, c: 0.80 here, while Chapter 41's own lessons read the same band at 0.90).
EC41 = data.reg("ch41.estimate_class")
CLS = {"class_no": list(EC41["classes"]),
       "definition_pct": [[lo, hi] for lo, hi in zip(EC41["maturity_lo_pct"], EC41["maturity_hi_pct"])],
       "low": [p / 100.0 for p in EC41["low_pct"]],
       "high": [p / 100.0 for p in EC41["high_pct"]],
       "confidence": A("class_band_confidence")}

# Chapter 41 reads the SAME band at its own interval: companion/ch41/model.py's Z95 is
# Phi^-1(0.95), i.e. a two-sided 0.90 band (P5 to P95).  Read it, never type it, so the
# sentence that names Chapter 41's choice cannot drift from Chapter 41's code (D-929(b)).
CONF41 = 2.0 * m.Phi(load(41, "model").Z95) - 1.0

# ---- other chapters, read by name
C5 = {"capex": data.reg("costs.capex_M"), "fixed": data.reg("costs.fixed_opex_M"), "var": data.reg("costs.variable_per_dose"),
      "life": data.reg("costs.lifetime_a"), "rate": data.reg("costs.discount_rate"),
      "reactor_share": data.reg("costs.reactor_share_for_pet")}
# ---- Chapter 52's FOUR scanner electrical loads, each read BY NAME and each a DIFFERENT quantity.
# They are never averaged (U-686), and every sentence that uses one names which.  Two of them are
# called "average" in Chapter 52 and are 50 % apart, which is why the name matters more than usual:
#   connected   elec.loads[scanner].P_kW          sizing a cable
#   effective   that P_kW x its own demand factor  sizing the network
#   scan_avg    elec.we_inputs.we5.scan_avg_kW     electricity cost of one scan
#   idle        elec.scanner.P_idle_kW             hours with no patient
_SC52 = [x for x in data.reg("elec.loads") if x["id"] == "scanner"][0]
C52 = {"connected_kW": float(_SC52["P_kW"]),
       "demand_factor": float(_SC52["df"]),
       "effective_kW": float(_SC52["P_kW"]) * float(_SC52["df"]),
       "scan_avg_kW": float(data.reg("elec.we_inputs")["we5"]["scan_avg_kW"]),
       "idle_kW": float(data.reg("elec.scanner")["P_idle_kW"])}

C43 = data.reg("ch43.delivery")
C43X = data.reg("ch43.expansion_costs")
HALF_LIFE_F18_MIN = data.half_life("F-18") / 60.0   # data.half_life returns seconds
M62C = load(62, "common")
M62 = load(62, "model")
M66 = load(66, "model")
M38 = load(38, "model")


def read_json(rel):
    with open(os.path.join(ROOT, rel), encoding="utf-8") as fh:
        return json.load(fh)


H62 = read_json("companion/ch62/expected/handover.json")
V62 = read_json("companion/ch62/expected/valid.json")
H66 = read_json("companion/ch66/expected/handover.json")
H68 = read_json("companion/ch68/expected/handover.json")


def read_kv(rel_path: str, key: str) -> float:
    """First number after the dotted leader of the line starting with `key` in another chapter's output."""
    with open(os.path.join(ROOT, rel_path), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(key):
                mt = re.search(r"\.{2,}\s*([-+0-9.eE]+)", line[len(key):])
                if mt:
                    return float(mt.group(1))
    raise KeyError(f"{key!r} not found in {rel_path}")


def _fdg_doses():
    with open(os.path.join(ROOT, "companion/ch05/expected/we5_lcod.txt"), encoding="utf-8") as fh:
        mt = re.search(r"FDG doses per year \(Ch 1 need\):\s*([0-9]+)", fh.read())
    return float(mt.group(1))


FDG_DOSES_PER_A = _fdg_doses()   # 4310, Chapter 5's reading of Chapter 1's need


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
