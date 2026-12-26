"""Read the book's two data files (the only sources of numbers).

  data/nuclear-data.yml      Appendix C: half-lives, decay branches, mass
                             excesses, abundances (tag (a), with source and
                             retrieval date on every entry)
  data/homayoun-register.yml Appendix D: every fictional (tag (c)) or benchmark
                             (tag (b)) value of the Homayoun campus

Usage:
    from homayoun import data
    data.half_life("F-18", "min")        # -> float
    data.mass_excess("O-18")             # -> MeV
    data.reg("pet.scanners")             # -> value (float/int/str)
    data.entry("pet.scanners")           # -> the whole dict (value, unit, tag ...)
"""
from __future__ import annotations

import functools
import os

import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NUCLEAR = os.path.join(ROOT, "data", "nuclear-data.yml")
REGISTER = os.path.join(ROOT, "data", "homayoun-register.yml")

TIME = {"s": 1.0, "min": 60.0, "h": 3600.0, "d": 86400.0, "a": 365.25 * 86400.0,
        "y": 365.25 * 86400.0, "ms": 1e-3, "us": 1e-6, "ns": 1e-9}


@functools.lru_cache(maxsize=None)
def _load(path: str) -> dict:
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def _overlays(folder: str) -> list[str]:
    import glob
    return sorted(glob.glob(os.path.join(ROOT, "data", folder, "*.yml")))


def _merge(base: dict, extra: dict, origin: str, path: str = "") -> None:
    """Merge an overlay into base; a key may be added, never redefined."""
    for k, v in extra.items():
        where = f"{path}.{k}" if path else k
        if k not in base:
            base[k] = v
        elif isinstance(base[k], dict) and isinstance(v, dict) and "value" not in v:
            _merge(base[k], v, origin, where)
        elif k in ("title_fa",) or base[k] == v:
            continue        # an identical duplicate (two writers) is harmless
        else:
            raise KeyError(f"{origin} redefines {where}")


@functools.lru_cache(maxsize=None)
def nuclear() -> dict:
    """data/nuclear-data.yml plus every data/nuclear.d/*.yml overlay
    (overlays add nuclides or entries; they never change existing ones)."""
    import copy
    d = copy.deepcopy(_load(NUCLEAR))
    for p in _overlays("nuclear.d"):
        _merge(d, _load(p) or {}, os.path.basename(p))
    return d


@functools.lru_cache(maxsize=None)
def register() -> dict:
    """data/homayoun-register.yml plus every data/register.d/*.yml overlay
    (one per chapter written in parallel; merged into Appendix D)."""
    import copy
    d = copy.deepcopy(_load(REGISTER))
    for p in _overlays("register.d"):
        _merge(d, _load(p) or {}, os.path.basename(p))
    return d


def convert_time(value: float, unit_from: str, unit_to: str) -> float:
    return value * TIME[unit_from] / TIME[unit_to]


def nuc(name: str) -> dict:
    try:
        return nuclear()["nuclides"][name]
    except KeyError:
        raise KeyError(f"nuclide {name} is not in data/nuclear-data.yml") from None


def half_life(name: str, unit: str = "s") -> float:
    h = nuc(name)["half_life"]
    return convert_time(float(h["value"]), h["unit"], unit)


def branch(name: str, mode: str) -> float:
    """Branching fraction (0..1) of a decay mode, e.g. branch('F-18', 'B+')."""
    for d in nuc(name)["decay"]:
        if d["mode"] == mode:
            return float(d["br"]) / 100.0
    raise KeyError(f"{name}: no decay mode {mode}")


def mass_excess(name: str) -> float:
    """Atomic mass excess in MeV (AME2020 value stored in keV)."""
    m = nuclear()["mass_excess"][name]
    return float(m["value"]) / 1000.0


def mass_excess_unc(name: str) -> float:
    return float(nuclear()["mass_excess"][name].get("unc", 0.0)) / 1000.0


def abundance(name: str) -> float:
    """Natural isotopic abundance as a fraction (stored in atom %)."""
    return float(nuclear()["abundance"][name]["value"]) / 100.0


def constant(name: str) -> float:
    return float(nuclear()["constants"][name]["value"])


def entry(path: str) -> dict:
    """A register entry by dotted path, e.g. 'pet.scanners'."""
    node = register()
    for key in path.split("."):
        try:
            node = node[key]
        except (KeyError, TypeError):
            raise KeyError(f"{path} is not in data/homayoun-register.yml") from None
    if not isinstance(node, dict) or "value" not in node:
        raise KeyError(f"{path} is a group, not an entry")
    return node


def reg(path: str):
    return entry(path)["value"]
