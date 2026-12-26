"""Worked examples 1, 3, 6 and 11."""
from __future__ import annotations

import json
import os

import c29 as c
import l29c as C
import l29d as D
import l29g as G
import setup29 as s
import t29chan as ch
from setup29 import Report, m


def ch28() -> dict:
    with open(os.path.join(c.ROOT, "companion", "ch28", "expected",
                           "handover.json"), encoding="utf-8") as fh:
        return json.load(fh)


CH28 = {"Ni": "yield.Ni64.Cu-64.12to9MeV", "Zn": "yield.Zn68.Ga-68.14to9MeV",
        "Y": "yield.Y89.Zr-89.14to9MeV"}


def per_proton(el: str, ei: float, eo: float, basis: str = "best") -> float:
    k, rx, _ = c.CH[el]["main"]
    return m.thick_yield(k, el, s.THETA[el][k.split("(")[0]]
                         / ch.atomic_weight(el), eo, ei, rx, basis)


def ratio28(el: str) -> float:
    """This chapter's yield in Chapter 28's band over Chapter 28's key."""
    h = ch28()
    ei = h[CH28[el] + ".energy_in"]["value"]
    eo = h[CH28[el] + ".energy_out"]["value"]
    return per_proton(el, ei, eo) / h[CH28[el] + ".per_proton"]["value"]


def we1() -> None:
    r = Report().line("Ni-64 for Cu-64: the band chosen by the rule")
    for b in ("best", "tendl"):
        ei, eo = s.windows(b)["Ni"]
        eu, ou = s.windows(b, rnd=3)["Ni"]
        r.line(f"{b}: {eu:.3f}->{ou:.3f}, printed {ei:g}->{eo:g} MeV; Y "
               f"{per_proton('Ni', ei, eo, b):.4e}")
    x = D.case("Ni")
    for k in ("Y", "EOB", "el", "all"):
        r.kv(k, x[k], ".5g")
    r.kv("saturation GBq/uA", m.sat_per_uA(x["Y"]), ".4g")
    r.kv("Cu-63 per Cu-64 atom made", x["rates"]["Cu-63"] / x["Y"], ".4g")
    full = per_proton("Ni", s.windows()["Ni"][0], 2.5)
    r.kv("share of yield kept", x["Y"] / full, ".4g")
    for e in (10.9, 10.95, 11.0, 11.1):
        r.kv(f"ratio at {e}", D.ratio("Ni", e), ".4f")
    r.save("companion/ch29/expected/we1.txt")


def we3() -> None:
    r = Report().line("Ni-64: recovery against the price of one batch")
    k = G.cost("Ni")
    for a, b in k.items():
        r.kv(a, b, ".5g")
    for rr in (0.0, 0.2, 0.5, 0.8, 0.9, 0.95):
        r.kv(f"cost at r = {rr}", k["no_recovery"] * (1 - rr) + k["proc"],
             ".1f")
    for f in (0.5, 2.0):
        r.kv(f"r* at price x {f}", k["r_star"] / f, ".3f")
    r.save("companion/ch29/expected/we3.txt")


def we6() -> None:
    r = Report().line("Current and heat for one batch of F-18")
    o = C.liquid()
    for q in (31.4, 45.5):
        for t in (1.0, 2.0):
            i = q / (o["sat GBq/uA"] * m.M3.saturation_factor(t, s.T_H["F-18"]))
            w = C.wall(i)
            r.line(f"{q} GBq, {t:g} h: {i:.2f} uA, {w['P']:.0f} W, water "
                   f"{w['T water C']:.0f} C, {w['p_sat bar']:.2f} bar")
    r.save("companion/ch29/expected/we6.txt")


def we11() -> None:
    r = Report().line("Bands of Chapters 3 and 28 beside the rule's bands")
    for el in ("Ni", "Zn", "Y"):
        a, b = D.case(el, s.CH3W[el]), D.case(el)
        r.line(f"{el}: this chapter / Chapter 28 in the same band "
               f"{ratio28(el):.6f}")
        for x in (a, b):
            mg = G.target_mass_mg(el, x["w"])["rt"]
            r.line(f"   {x['w'][0]:g}->{x['w'][1]:g}: EOB {x['EOB']:.3f} GBq, "
                   f"element {x['el']:.5f}, all {x['all']:.5f}, "
                   f"{mg:.0f} mg/cm2")
            p2 = c.CH[el]["p2n"][2]
            r.line(f"      {p2} atoms per product atom "
                   f"{x['rates'][p2] / x['Y']:.4f}")
    r.save("companion/ch29/expected/we11.txt")


if __name__ == "__main__":
    we1()
    we3()
    we6()
    we11()
