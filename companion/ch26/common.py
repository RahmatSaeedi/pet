"""Chapter 26 shared inputs: every data key the programs use, in one place.

Evaluated data (tag a) come from data/nuclear-data.yml and its overlays (Ch 6
neutron_xs, Ch 24 Al-28). Benchmark values (tag b) from the register (hrr,
hrr_xs2g, hrr_anl) and Chapter 10's named hand-over file. Teaching values
(tag c) from data/register.d/ch26.yml (group ch26, A-500 ... A-519).
Chapter 10 owns the absolute HRR trap flux: this chapter reads it by name and
never computes its own.
"""
from __future__ import annotations

import csv as _csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
ROOT = os.path.dirname(COMP)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report  # noqa: E402,F401
import model  # noqa: E402  (companion/ch26/model.py)

NA = model.NA
BARN = model.BARN
m6 = load(6, "model")
i6 = load(6, "inputs")


def t26(key: str):
    """Teaching value of this chapter (group ch26, tag c)."""
    return data.reg("ch26." + key)


def nx() -> dict:
    return data.nuclear()["neutron_xs"]


def sigma(nuclide: str, q: str) -> float:
    return float(nx()["nuclides"][nuclide][q]["value"])


def element_xs(el: str, q: str) -> float:
    """Natural-element cross section in barn (Sears 1992 via Chapter 6 `elements`).
    A target of natural material absorbs on EVERY isotope (and on oxygen):
    Sigma_a of a body is built from these, not from one nuclide (Lesson d-oneovv)."""
    return float(nx()["elements"][el][q])


def atomic_weight(el: str) -> float:
    return float(data.nuclear()["atomic_weight"][el]["value"])


def density(el: str) -> float:
    return float(data.reg(f"materials06.density_{el}"))


def n_density(rho: float, molar: float, atoms_per_formula: float = 1.0,
              fraction: float = 1.0) -> float:
    """Atoms per cm3 of the absorber nuclide: rho/M x atoms per formula unit
    x isotopic fraction x N_A."""
    return rho / molar * atoms_per_formula * fraction * NA


def lu2o3_molar() -> float:
    return 2.0 * atomic_weight("Lu") + 3.0 * atomic_weight("O")


def lu_pellet_n176(enrichment: float | None = None, rel_density: float | None = None) -> float:
    """Lu-176 atoms per cm3 of the homogenised Lu2O3 pellet (A-500, A-440)."""
    en = float(t26("bodies")["lu_pellet_enrichment"]) if enrichment is None else enrichment
    rd = float(t26("bodies")["lu_rel_density"]) if rel_density is None else rel_density
    rho = float(data.reg("ch23.target_props")["Lu2O3"]["density"]) * rd
    return n_density(rho, lu2o3_molar(), 2.0, en)


LU176_NATURAL = 0.02586   # Lu-176 abundance of natural lutetium (Ch 6 / CIAAW)


def lu_pellet_xs(enrichment: float | None = None, rel_density: float | None = None) -> dict:
    """Macroscopic cross sections of the homogenised Lu2O3 pellet, summed over EVERY
    absorber of the formula unit: Lu-176, Lu-175 (abundance 1 - enrichment) and three O
    per two Lu (2200 m/s absorption, bound scattering; Sears via Chapter 6).
    Lu-176 alone is the right Sigma_a only above ~99 % of the absorption, i.e. for the
    enriched pellets (60 %: Lu-175 and O add 0.68 %; 80 %: 0.25 %); for NATURAL lutetium
    Lu-175 carries 27.7 % of the thermal absorption and the sum is 38 % larger.

    Returns n176 (Lu-176 atoms/cm3), sa, ss (all absorbers), sa176 (Lu-176 only) and the
    background bg_a0, bg_s (everything that is not Lu-176: absorption at 2200 m/s, which
    the energy-dependent integral continues as 1/v, and constant scattering)."""
    en = float(t26("bodies")["lu_pellet_enrichment"]) if enrichment is None else enrichment
    n176 = lu_pellet_n176(enrichment, rel_density)
    n_lu = n176 / en
    n_175 = n_lu * (1.0 - en)
    n_o = 1.5 * n_lu
    sa176 = n176 * sigma("Lu-176", "sigma_a") * BARN
    ss176 = n176 * sigma("Lu-176", "sigma_s_bound") * BARN
    bg_a0 = (n_175 * sigma("Lu-175", "sigma_a") + n_o * element_xs("O", "sigma_a")) * BARN
    bg_s = (n_175 * sigma("Lu-175", "sigma_s_bound") + n_o * element_xs("O", "sigma_s_bound")) * BARN
    return dict(n176=n176, sa=sa176 + bg_a0, ss=ss176 + bg_s, sa176=sa176, ss176=ss176,
                bg_a0=bg_a0, bg_s=bg_s, share_other=bg_a0 / (sa176 + bg_a0))


def macro(n: float, sigma_b: float) -> float:
    return n * sigma_b * BARN


def water_t(t_c: float = 38.0) -> float:
    return t_c + 273.15


def water_two_group() -> dict[str, float]:
    """EIR water constants of the thermal group (Ch 10 hrr_xs2g.water):
    D1, D2, Sa1, Sa2, S12; L2 = sqrt(D2/Sa2)."""
    r = [float(v) for v in data.reg("hrr_xs2g.water")]
    out = dict(D1=r[0], D2=r[1], Sa1=r[2], Sa2=r[3], S12=r[4])
    out["L2"] = math.sqrt(out["D2"] / out["Sa2"])
    return out


def ch10_handover(key: str) -> float:
    path = os.path.join(COMP, "ch10", "expected", "trap_flux_handover.json")
    with open(path) as fh:
        return float(json.load(fh)["fluxes"][key]["value"])


def spectrum(pos: str) -> tuple[float, float]:
    """(phi_th, f) of a position by name. Trap and core: phi_th from Chapter 10's hand-over
    (ANL), f from Chapter 6 (spectra06.f_ratio; the trap value 23 is the mean over the
    water-filled trap of the book's own Monte Carlo). Graphite and pneumatic: teaching values."""
    i = ["trap", "in-core", "graphite", "pneumatic"].index(pos)
    f = float(data.reg("spectra06.f_ratio")[i])
    if i < 2:
        return ch10_handover("anl.bol.phi_th." + ("trap_vol_avg", "fuel_avg")[i] + ".axial_avg"), f
    return float(data.reg("spectra06.phi_th")[i]), f


F_TRAP = float(data.reg("spectra06.f_ratio")[0])
F_CORE = float(data.reg("spectra06.f_ratio")[1])


def return_number(radius_cm: float) -> float:
    """r(R) of a long cylinder in water: the Monte Carlo table of l_return.py, linear in ln R."""
    import numpy as np
    path = os.path.join(HERE, "expected", "return_table.json")
    with open(path, encoding="utf-8") as fh:
        t = json.load(fh)
    r = np.array(t["R_cm"])
    assert r[0] <= radius_cm <= r[-1], radius_cm
    return float(np.interp(math.log(radius_cm), np.log(r), t["r"]))


def ch10_sigma_eff() -> float:
    """Sigma_eff of the trap (1/cm), printed by Chapter 10 (lesson_h_load.txt)."""
    import re
    txt = open(os.path.join(COMP, "ch10", "expected", "lesson_h_load.txt"), encoding="utf-8").read()
    return float(re.search(r"S_eff \(least squares through 0\) \.+ ([\d.]+)", txt).group(1))


def ch10_ratio_table() -> dict[str, float]:
    """Relative thermal-group fluxes of the equivalent cylinder (Ch 10
    tbl-ch10-positions, fixed power): read from diagrams/data/ch10-positions.csv."""
    path = os.path.join(ROOT, "diagrams", "data", "ch10-positions.csv")
    names = ["trap_centre", "trap_avg", "fuel_inner_edge", "fuel_avg", "fuel_outer_edge", "refl_peak"]
    out = {}
    with open(path, newline="") as fh:
        for row, nm in zip(_csv.DictReader(fh), names):
            out[nm] = float(row["th"])
    return out


def ch10_reflector_profile() -> tuple[list[float], list[float]]:
    """phi2(r)/phi2(fuel average) of the water-reflector equivalent cylinder
    (Ch 10 diagrams/data/ch10-trap-flux.csv)."""
    path = os.path.join(ROOT, "diagrams", "data", "ch10-trap-flux.csv")
    r, f2 = [], []
    with open(path, newline="") as fh:
        for row in _csv.DictReader(fh):
            r.append(float(row["r"]))
            f2.append(float(row["f2"]))
    return r, f2


def lattice_cell_cm() -> tuple[float, float]:
    """Lattice cell (pitch) 7.7 x 8.1 cm (hrr.pitch, D-916): NOT the element size."""
    px, py = (float(v) / 10.0 for v in str(data.reg("hrr.pitch")).split("x"))
    return px, py


def element_box_cm() -> tuple[float, float]:
    """Element outer cross-section 7.6 x 8.05 cm (hrr.element_size, D-916)."""
    px, py = (float(v) / 10.0 for v in str(data.reg("hrr.element_size")).split("x"))
    return px, py


def active_height_cm() -> float:
    return float(data.reg("hrr.active_height")) / 10.0


def write_csv(name: str, header: list[str], rows: list[list]) -> None:
    path = os.path.join(ROOT, "diagrams", "data", f"ch26-{name}.csv")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = _csv.writer(fh)
        w.writerow(header)
        for r in rows:
            w.writerow([f"{v:.6g}" if isinstance(v, float) else v for v in r])


def save(rep: "Report", name: str) -> None:
    rep.save(f"companion/ch26/expected/{name}.txt")
