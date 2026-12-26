r"""Chapter 62 shared inputs.

Where each input comes from:
  register group procure62 (A-1220 ... A-1235, tag c): this chapter's teaching values
  register group ch40.nonconformance (A-791, tag c): the relative cost of a nonconformance by stage,
      read by name in the design-responsibility lesson (Chapter 40's value, never restated)
  Chapter 58 (lesson sec-ch58-e-test): the zero-failure bound 1 - alpha^(1/n) is the same relation
Raw strings only."""
from __future__ import annotations

import json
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
RET = "2026-12-04"


def out(name: str) -> str:
    return f"companion/ch62/expected/{name}.txt"


def A(name: str):
    return data.reg("procure62." + name)


CH = A("chain")
LL = A("long_lead")
DL = A("delivery")
CC = A("common_cause")
CT = A("contract")
RS = A("responsibility")
VD = A("vendor_data")
BD = A("bids")
TC = A("tco")
MB = A("makebuy")
QL = A("qualification")
SP = A("sampling")
IF = A("interfaces")
IC = A("icd_network")
SR = A("spares")
WI = A("we_inputs")
WP = A("we_lot_plan")
NC40 = data.reg("ch40.nonconformance")

TASKS = [(t[0], t[1], list(t[2])) for t in CH["tasks"]]
ITEMS = [(t[0], float(t[1]), float(t[2])) for t in DL["items"]]


_RES, _L, _ = m.cpm(TASKS)
OPEN_YEARS = (_L - _RES["award"]["EF"]) / 365.0     # contract signed (day 120) to opening (day 422): 302 d


def life_cost(i, r, life=None):
    """Total cost of ownership of bid i at the REAL rate r, present value on the day of the contract."""
    an = BD["opex_per_year"][i] + BD["spares_per_year"][i] + BD["downtime_h_per_year"][i] * BD["downtime_cu_per_h"]
    return m.tco(BD["price"][i], TC["payment_milestones"], an, life or BD["life_years"], r, OPEN_YEARS)


WRITE = False   # a program sets c.WRITE = (__name__ == "__main__"): an import must not rewrite the book


def publish(**values) -> None:
    """Merge UNROUNDED comparison values into expected/valid.json (D-945)."""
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
