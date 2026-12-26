"""Shared photon helpers of Chapter 23: material coefficients (NIST, mixture
rule), the teaching three-group spectrum (A-442) and the core mixture
(Ch 8's teaching cell mixture A-140 with benchmark uranium)."""
from __future__ import annotations

from common import atomic_weight, data, model, photon_at, t23, water_props

COMPOUNDS = {"TeO2": {"Te": 1, "O": 2}, "MoO3": {"Mo": 1, "O": 3},
             "Lu2O3": {"Lu": 2, "O": 3}}
ELEMENTS = ("H", "O", "Al", "Fe", "Cu", "Mo", "Te", "Lu", "U")


def muen(material: str, e: float, kind: str = "muen") -> float:
    """Mass coefficient (cm2/g) of an element, water, a compound or the core
    mixture at energy e (MeV)."""
    if material in ELEMENTS or material == "water":
        return photon_at(material, e, kind)
    if material in COMPOUNDS:
        w = model.compound_mass_fractions(COMPOUNDS[material],
                                          {el: atomic_weight(el) for el in COMPOUNDS[material]})
        return sum(f * photon_at(el, e, kind) for el, f in w.items())
    if material == "mix":
        w = core_mixture()["mass_fractions"]
        return sum(f * muen(k, e, kind) for k, f in w.items())
    raise KeyError(material)


def spectrum() -> tuple[list[float], list[float]]:
    s = t23("photon_spectrum")
    return [float(x) for x in s["E_MeV"]], [float(x) for x in s["energy_fraction"]]


def spectrum_avg(material: str, kind: str = "muen") -> float:
    e, w = spectrum()
    return model.spectrum_average(w, [muen(material, x, kind) for x in e])


def core_mixture() -> dict:
    """Homogenized fuel cell: water and Al volume fractions of Ch 8 (A-140),
    water at 38 C (NIST), uranium of one standard element over the cell."""
    fw = float(data.reg("slowing08.water_fraction"))
    fal = float(data.reg("slowing08.al_fraction"))
    rho_al = float(data.reg("slowing08.al_density"))
    rho_w = water_props(float(data.reg("hrr.inlet_temperature")))["rho"] / 1000.0
    m235 = float(data.reg("hrr.u235_per_standard"))
    enr = float(data.reg("hrr.enrichment")) / 100.0
    px, py = (float(v) / 10.0 for v in str(data.reg("hrr.pitch")).split("x"))
    h = float(data.reg("hrr.active_height")) / 10.0
    rho_u = m235 / enr / (px * py * h)
    parts = {"water": fw * rho_w, "Al": fal * rho_al, "U": rho_u}
    rho = sum(parts.values())
    return {"partial": parts, "rho": rho,
            "mass_fractions": {k: v / rho for k, v in parts.items()},
            "rho_w": rho_w}
