"""Products of an energy band: nuclei per proton for every channel,
activities at and after the end of bombardment, purity measures."""
from __future__ import annotations

from c29 import CH, M3, data, m

STABLE = ("Cu-63",)


def t_half_h(nuc: str) -> float:
    return data.half_life(nuc, "h")


def mean_mass(theta: dict) -> float:
    """Mean molar mass (g/mol, from mass numbers) of an isotopic mix: turns
    a mass of enriched metal into a number of atoms."""
    return sum(v * float(k.split("-")[1]) for k, v in theta.items())


def atomic_weight(el: str) -> float:
    """Molar mass used in a YIELD: the same natural value that stands in
    Chapter 28's S(E), because Y = N_A theta/A * integral(sigma/S) and S goes
    as Z/A: A cancels only if both factors use the same A."""
    return m.M28.MATERIALS[m.METAL[el]]["A"]


def mass_factor(el: str, theta: dict) -> float:
    """True mass thickness of the enriched metal over that of the natural
    element for the same energy loss (atoms per cm2 are what stops)."""
    return 1.0 if el == "Y" else mean_mass(theta) / atomic_weight(el)


def channels(el: str) -> list:
    d = CH[el]
    return [d["main"], d["p2n"]] + list(d["others"])


def split_rates(el: str, theta: dict, e_in: float, e_out: float,
                basis: str = "best") -> dict:
    """{channel key: nuclei per proton}."""
    out = {}
    for key, rx, _ in channels(el):
        iso = key.split("(")[0]
        if iso in theta:
            out[key] = m.thick_yield(key, el, theta[iso] / atomic_weight(el),
                                     e_out, e_in, rx, basis)
    return out


def rates(el: str, theta: dict, e_in: float, e_out: float,
          basis: str = "best") -> dict:
    """{product: nuclei per proton}, channels that feed it added."""
    sp = split_rates(el, theta, e_in, e_out, basis)
    out: dict[str, float] = {}
    for key, _, prod in channels(el):
        if key in sp:
            out[prod] = out.get(prod, 0.0) + sp[key]
    return out


def activities(rate: dict, i_uA: float, t_irr_h: float,
               t_wait_h: float) -> dict:
    """Bq of each radioactive product t_wait_h after EOB."""
    out = {}
    for prod, y in rate.items():
        if prod in STABLE:
            continue
        th = t_half_h(prod)
        out[prod] = m.eob(y, i_uA, t_irr_h, th) * M3.decay_factor(t_wait_h, th)
    return out


def element_purity(act: dict, main: str) -> float:
    """Share of the product in the activity of its OWN element's isotopes."""
    el = main.split("-")[0]
    return act[main] / sum(v for k, v in act.items() if k.split("-")[0] == el)


def all_purity(act: dict, main: str) -> float:
    return act[main] / sum(act.values())
