"""Chapter 5 shared inputs (register keys in one place) and Chapter 1 links."""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
import model  # noqa: E402  (companion/ch05/model.py)

PRODUCTS_PET = ["F-18", "C-11", "N-13", "Ga-68", "Cu-64", "Zr-89", "I-124"]


def mass_number(name: str) -> int:
    return int(name.split("-")[1].rstrip("m"))


def fdg_need_per_year() -> float:
    """Annual FDG need of the catchment (Chapter 1, WE 1-1)."""
    ch1 = load(1, "model")
    inp = load(1, "inputs")
    return sum(v for _, v in ch1.epi_scans(data.reg("campus.catchment_population"),
                                          inp.fdg_indications()))


def all_need_per_year() -> float:
    ch1 = load(1, "model")
    inp = load(1, "inputs")
    return sum(v for _, v in ch1.epi_scans(data.reg("campus.catchment_population"),
                                          inp.indications()))
