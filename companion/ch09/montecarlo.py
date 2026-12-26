"""Reads the continuous-energy Monte Carlo runs kept in research/ch09-montecarlo/
(Program.cs; ENDF/B-VIII.0, hydrogen bound in water; plate cell, bare box and
whole core). Nothing is run here: the functions return k, its standard error,
the number of histories and the reaction tallies per fission neutron.

Groups of the tallies: 1 above 5.53 keV, 2 down to 0.625 eV, 3 below."""
from __future__ import annotations

import os
import re

from homayoun import data

FOLDER = os.path.join(data.ROOT, "research", "ch09-montecarlo")
LOADING_FILE = "results-loading-water2.txt"


def runs(name: str) -> list[dict]:
    """Every run of one results file: options, k, se, histories, tallies."""
    out: list[dict] = []
    path = os.path.join(FOLDER, name)
    if not os.path.exists(path):
        return out
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if "-> k =" in line:
                head, tail = line.split("-> k =")
                opt = {"geo": "cell", "n": "300000", "act": "60"}
                opt.update(t.split("=", 1) for t in head.split() if "=" in t)
                nums = re.findall(r"[\d.]+", tail)
                lk = re.search(r"fast ([\d.]+) epi ([\d.]+) th ([\d.]+) n2n ([\d.]+)", tail)
                out.append({"opt": opt, "k": float(nums[0]), "se": float(nums[1]),
                            "hist": int(opt["n"]) * int(opt["act"]),
                            "leak": [float(lk[i]) for i in (1, 2, 3)],
                            "n2n": float(lk[4]), "t": {}})
            elif out and line.startswith("  "):
                f = line.split()
                out[-1]["t"][(f[0], int(f[1][1]))] = {
                    f[i]: float(f[i + 1]) for i in range(2, len(f), 2)}
    return out


def find(name: str, **want) -> dict:
    """The one run whose options equal `want` (missing options must be absent)."""
    base = {"geo", "n", "act", "skip", "v", "seed"}
    hit = [r for r in runs(name)
           if {k: v for k, v in r["opt"].items() if k not in base or k in want} == want]
    if len(hit) != 1:
        raise LookupError(f"{name}: {len(hit)} runs with {want}")
    return hit[0]


def cell_leu() -> dict:
    return runs("results-cell.txt")[0]


def balance(run: dict) -> dict:
    """Absorptions and new neutrons per source neutron, by group."""
    s = lambda g, q: sum(v.get(q, 0.0) for (_, b), v in run["t"].items() if b == g)
    b = {"fast": s(1, "a5") + s(1, "c8") + s(1, "f8") + s(1, "oth"),
         "epi_u5": s(2, "a5"), "epi_u8": s(2, "c8") + s(2, "f8"), "epi_other": s(2, "oth"),
         "th_u": s(3, "a5") + s(3, "c8") + s(3, "f8"), "th_other": s(3, "oth"),
         "new_fast": s(1, "nuF"), "new_epi": s(2, "nuF"), "new_th": s(3, "nuF"),
         "n2n": run["n2n"], "k": run["k"], "se": run["se"], "hist": run["hist"]}
    b["f"] = b["th_u"] / (b["th_u"] + b["th_other"])
    b["eta"] = b["new_th"] / b["th_u"]
    return b


def thermal_sigma(run: dict, region: str, what: str) -> float:
    """Thermal-group macroscopic cross section of a region (tally / flux)."""
    t = run["t"][(region, 3)]
    return t[what] / t["flux"]


def water_scatter_ratio() -> float:
    """Total thermal-group cross section of water in the LEU cell over that of the
    thick water outside the core: how much less the water of the lattice scatters."""
    thick = find("results-core-box-fuels.txt", geo="core")
    return (thermal_sigma(cell_leu(), "water", "col")
            / thermal_sigma(thick, "reflwater", "col"))
