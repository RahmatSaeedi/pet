"""Chapter 31 shared inputs. Nothing is typed here that a data file owns:
nuclear data come from data/nuclear*.yml, teaching values from the register
group ch31, and positions, fluxes and trap capacity are READ BY NAME from
Chapter 26's hand-over (D-908: one quantity, one owner).
"""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402
import model as m  # noqa: E402  (companion/ch31/model.py)

RETRIEVED = "2026-12-02"
H26_JSON = os.path.join(ROOT, "companion", "ch26", "expected", "handover.json")
_H26: dict = {}


def h26(key: str) -> float:
    """Value of a Chapter 26 hand-over key, read by its full name."""
    if not _H26:
        with open(H26_JSON, encoding="utf-8") as fh:
            _H26.update(json.load(fh))
    return float(_H26[key]["value"])


def reg(key: str):
    return data.reg("ch31." + key)


def nx() -> dict:
    return data.nuclear()["neutron_xs"]


def xs(nuc: str, q: str) -> float:
    return float(nx()["nuclides"][nuc][q]["value"])


def xs_el(el: str, q: str) -> float:
    """Natural-element cross section (sigma_a, sigma_s_bound), Sears 1992 via Chapter 6."""
    return float(nx()["elements"][el][q])


def aw(el: str) -> float:
    return float(data.nuclear()["atomic_weight"][el]["value"])


def theta(nuc: str) -> float:
    """Atom fraction (1.0 for a mono-isotopic element)."""
    ab = data.nuclear()["abundance"]
    return float(ab[nuc]["value"]) / 100.0 if nuc in ab else 1.0


def gamma_line(product: str, e_keV: float) -> float:
    """Photons per decay of the line nearest e_keV (ENSDF, percent -> fraction)."""
    g = min(data.nuc(product)["gammas"], key=lambda x: abs(x["E_keV"] - e_keV))
    return g["I_pct"] / 100.0


# analyte table: product, target, line energy (keV), element symbol
ANALYTES = {
    "Au-198": ("Au-197", 411.8, "Au"),
    "Co-60": ("Co-59", 1332.5, "Co"),
    "Mn-56": ("Mn-55", 846.8, "Mn"),
    "Mo-99": ("Mo-98", 739.5, "Mo"),
    "Zn-65": ("Zn-64", 1115.5, "Zn"),
}


def analyte(product: str) -> dict:
    tgt, e, el = ANALYTES[product]
    return {"product": product, "target": tgt, "E": e, "el": el,
            "M": aw(el), "th": theta(tgt), "gam": gamma_line(product, e),
            "s0": xs(tgt, "sigma_g"), "i0": xs(tgt, "I_g"),
            "lam": m.math.log(2) / data.half_life(product, "s")}


def k0(product: str) -> float:
    a, au = analyte(product), analyte("Au-198")
    return m.k0_au(au["M"], au["th"], au["gam"], au["s0"],
                   a["M"], a["th"], a["gam"], a["s0"])


# Chapter 26 hand-over keys read by this chapter, written out in full so that
# tools/check_handover.py can resolve every one of them.
POS_KEYS = {
    "graphite_row": ("position.graphite_row.phi_th", "position.graphite_row.f"),
    "in-core_fuel_avg": ("position.in-core_fuel_avg.phi_th",
                         "position.in-core_fuel_avg.f"),
    "flux_trap_average": ("position.flux_trap_average.phi_th",
                          "position.flux_trap_average.f"),
    "pneumatic_tube": ("position.pneumatic_tube.phi_th",
                       "position.pneumatic_tube.f"),
}
CAP_KEYS = {
    "Lu-177": ("capacity.Lu-177.per_cycle_GBq",
               "demand.Lu_Ch_5_basis.GBq_per_cycle",
               "demand.Lu_Ch_5_basis.share_of_trap"),
    "I-131": ("capacity.I-131.per_cycle_GBq",
              "demand.I-131_Ch_5_basis.GBq_per_cycle",
              "demand.I-131_Ch_5_basis.share_of_trap"),
    "Cu-64": ("capacity.Cu-64.per_cycle_GBq",
              "demand.Cu-64_Ch_5_basis.GBq_per_cycle",
              "demand.Cu-64_Ch_5_basis.share_of_trap"),
}


def position(name: str) -> dict:
    """phi_th (n_th v0) and f of a Chapter 26 position, by name."""
    kp, kf = POS_KEYS[name]
    return {"name": name, "phi_th": h26(kp), "f": h26(kf)}


def trap_row(iso: str) -> dict:
    """Whole-trap capacity (GBq per cycle) and modelled demand of one isotope."""
    kc, kd, ks = CAP_KEYS[iso]
    return {"cap": h26(kc), "dem": h26(kd), "share": h26(ks)}


def fa(x) -> str:
    return str(x).translate(str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹"))
