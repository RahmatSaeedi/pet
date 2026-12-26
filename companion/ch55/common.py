"""Chapter 55 shared inputs, read by name.

  register group waste (data/register.d/ch55.yml): this chapter's own teaching values;
  data/nuclear-data.yml: half-lives and photon lines (tag a);
  Chapter 4 generator rows, Chapter 32 hot-cell week and air-kerma constants, Chapter 29 foil,
  Chapter 50 ionic load, Chapter 14 elements a year, Chapter 22 decay heat of the rack."""
from __future__ import annotations

import json
import os
import re
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
for _p in (COMP, HERE):
    if _p in sys.path:
        sys.path.remove(_p)
    sys.path.insert(0, _p)

from homayoun import data  # noqa: E402
from homayoun.report import ROOT, WIDTH, Report as _Report  # noqa: E402
import model as m  # noqa: E402

DAY = 86400.0
YR = 365.25 * DAY
HOUR = 3600.0


class Report(_Report):
    """The house report; a long line of words is folded instead of refused (tables are never folded)."""

    def line(self, s=""):
        if len(s) <= WIDTH or "---" in s:
            return super().line(s)
        for part in textwrap.wrap(s, WIDTH, subsequent_indent="      ", break_long_words=False):
            super().line(part)
        return self


def out(name: str) -> str:
    return f"companion/ch55/expected/{name}.txt"


def W(name: str):
    return data.reg("waste." + name)


def T(nuclide: str) -> float:
    """Half-life in seconds."""
    return data.half_life(nuclide, "s")


def _hand(ch: str) -> dict:
    with open(os.path.join(COMP, ch, "expected", "handover.json"), encoding="utf-8") as fh:
        return json.load(fh)


H32, H29, H50 = _hand("ch32"), _hand("ch29"), _hand("ch50")


def k(hand: dict, key: str) -> float:
    return float(hand[key]["value"])


def gamma_k(nuclide: str) -> float:
    """Air-kerma-rate constant: Chapter 32's key, or the same method where Chapter 32 has none."""
    if "gammaK." + nuclide in H32:
        return k(H32, "gammaK." + nuclide)
    air = data.nuclear()["air32"]
    lines = [(g["E_keV"], g["I_pct"] / 100) for g in data.nuc(nuclide)["gammas"]]
    lines += [(511.0, 2 * d["br"] / 100) for d in data.nuc(nuclide)["decay"] if d["mode"] == "B+"]
    return m.air_kerma_constant(lines, list(air["E_MeV"]), list(air["mu_en_rho_cm2_g"]))


def scenario_level(nuclide: str) -> float:
    """Level of the heap scenario: criterion over dose per Bq/g (invented scenario, tag c)."""
    kg, r, h = PILE["mass_kg"], PILE["distance_m"], PILE["hours"]
    eff = m.tank_activity_filling(1.0, T(nuclide), h * HOUR) / HOUR
    return PATH["dose_criterion_uSv_a"] / (gamma_k(nuclide) * kg * 1e3 / 1e6 / r ** 2 * eff)


def printed(ch: str, name: str, label: str) -> float:
    """A computed number that another chapter prints but does not publish as a key."""
    with open(os.path.join(COMP, ch, "expected", name + ".txt"), encoding="utf-8") as fh:
        for line in fh:
            mt = re.match("^ *" + re.escape(label) + r" \.+\s+([0-9.]+)", line)
            if mt:
                return float(mt.group(1))
    raise ValueError(f"{label} not found in {ch}/{name}.txt")


PUZ, CLR, STR, SOL, LIQ = W("puzzle_barrels"), W("clearance_placeholder"), W("stream_fractions"), W("solid_streams"), W("liquid_streams")
RES, FOIL, GEN, POOL = W("resin"), W("foil_target"), W("generator_end_of_life"), W("fuel_pool")
MEAS, PATH, UNC, LONG = W("measurement"), W("clearance_pathway"), W("uncertainty"), W("long_lived_store")
MIX, SEG, PILE, LEVELS, CU = W("lesson_mix"), W("segregation"), W("pile_scenario"), W("example_levels"), W("cu64_waste_mix")
LEVELS2, STORE, DRUM = W("example_levels_moderate"), W("store_example"), W("drum_model")
L1 = CLR["specific_Bq_g"]
LL = LIQ["discharge_placeholder_Bq_L"]

_cell = data.reg("ch32.hotcell_week") if "ch32" in data.register() else None
if _cell is None:
    for _g, _v in data.register().items():
        if isinstance(_v, dict) and "hotcell_week" in _v:
            _cell = _v["hotcell_week"]["value"]
BATCH_GBQ = _cell["fdg_batch_GBq_EOB"] * m.factor(T("F-18"), _cell["fdg_eob_to_cell_min"] * 60.0)
WEEK_GBQ = BATCH_GBQ * STR["workdays_per_week"]          # F-18 that reaches the hot cell in a week

GE68_A_CAL = data.reg("gen_ge68.a_cal_GBq")
GE68_SHELF = data.reg("gen_ge68.shelf_life_months")
Y_FDG = data.reg("fdg.synthesis_yield_ndc")
T_SYN = data.reg("fdg.synthesis_min")

ELEMENTS_A = printed("ch14", "we5_elements", "physical elements per year")
RACK_KW = printed("ch22", "l_storage_b", "total rack decay power (uniform ages)")
RACK_N = printed("ch22", "l_storage_b", "elements in the rack after it")


def heat(label: str) -> float:
    """Total decay heat of one element in W at a labelled age, from Chapter 22's printed table."""
    with open(os.path.join(COMP, "ch22", "expected", "l_storage_a.txt"), encoding="utf-8") as fh:
        for line in fh:
            mt = re.match("^" + re.escape(label) + r"\s{2,}([0-9.]+)\s+[0-9.]+\s*$", line)
            if mt:
                return float(mt.group(1))
    raise ValueError(label + " not found")


GAMMA_F18 = k(H32, "gammaK.F-18")
GAMMA_CO60 = k(H32, "gammaK.Co-60")
