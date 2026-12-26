r"""Chapter 66 shared inputs.  Register group ops66 (A-1300 ... A-1319, tag c) holds this chapter's teaching
values.  READ BY NAME from the rest of the book, never restated here:
  psa.bathtub, psa.components, psa.testing, psa.bayes   Chapter 38 (A-740 ... A-746)
  ram.cyclotron_mtbf_d, ram.cyclotron_mttr_d            Chapter 5 (A-093)
  reliability.common_cause_beta                         Chapter 5 (A-083)
  hrr.clad_thickness                                    benchmark core register
  materials24.griess_facts                              Chapter 24
  ch27 unit_out_probability                             Chapter 27 (A-531)
  Chapter 62 model: pois_pmf, pois_cdf, min_spares; Chapter 41 model: lincoln_petersen, chapman
  Chapter 38 model: weibull_r, weibull_h, avail_ss, gamma_update, birth_death_state
  printed outputs of Chapter 14 (ds2_cycle in ch18) and Chapter 24 read by label (read_kv)
Raw strings only."""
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
from homayoun.chapters import load  # noqa: E402
from homayoun.report import ROOT, Report  # noqa: E402
import model as m  # noqa: E402

m38 = load(38, "model")
m41 = load(41, "model")
m62 = load(62, "model")

NL = chr(10)
RET = "2026-12-05"
WRITE = False


class Rep(Report):
    """a report whose long lines are folded at 76 columns"""

    def line(self, txt=""):
        for part in str(txt).split(NL):
            for q in (textwrap.wrap(part, 76, subsequent_indent="    ", drop_whitespace=False) or [""]):
                super().line(q)
        return self


def out(name: str) -> str:
    return f"companion/ch66/expected/{name}.txt"


def A(name: str):
    return data.reg("ops66." + name)


def read_kv(rel_path: str, key: str) -> float:
    """First number after the dotted leader of the line starting with `key` in another chapter's output."""
    with open(os.path.join(ROOT, rel_path), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(key):
                mt = re.search(r"\.{2,}\s*([-+0-9.eE]+)", line[len(key):])
                if mt:
                    return float(mt.group(1))
    raise KeyError(f"{key!r} not found in {rel_path}")


def read_row(rel_path: str, first: str):
    with open(os.path.join(ROOT, rel_path), encoding="utf-8") as fh:
        for line in fh:
            cells = line.split()
            if cells and cells[0] == first:
                return cells
    raise KeyError(f"row {first!r} not found in {rel_path}")


def publish(**values) -> None:
    """Merge UNROUNDED comparison values into expected/valid.json (D-945); an import writes nothing."""
    if not WRITE:
        return
    path = os.path.join(HERE, "expected", "valid.json")
    cur = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            cur = json.load(fh)
    cur.update({k: float(v) for k, v in values.items()})
    with open(path, "w", encoding="utf-8", newline=NL) as fh:
        json.dump(cur, fh, indent=1, sort_keys=True)
        fh.write(NL)


POL, CH, MT, FM, RC, CM = A("policy"), A("chain"), A("maint"), A("fmea"), A("rcm"), A("cm")
SP, LG, OB, AG, PG = A("spares_multi"), A("logistic"), A("obsolescence"), A("ageing"), A("prog")
ST, SK, RE, SC, RD, WI = A("staff"), A("skill"), A("records"), A("schedule"), A("records_data"), A("we_inputs")
FS = A("fmea_scale")

BATH = data.reg("psa.bathtub")
COMP = data.reg("psa.components")
TEST = data.reg("psa.testing")
BAYES = data.reg("psa.bayes")
CY_MTBF = float(data.reg("ram.cyclotron_mtbf_d"))
CY_MTTR = list(data.reg("ram.cyclotron_mttr_d"))
BETA5 = float(data.reg("reliability.common_cause_beta"))
CLAD_MM = float(data.reg("hrr.clad_thickness"))
GF = data.reg("materials24.griess_facts")
