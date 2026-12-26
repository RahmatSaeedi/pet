"""Lesson e-enrich: the arithmetic of target enrichment (enrichment is a given
parameter: no method appears). Output: expected/l_e_enrich.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data


# [start: solve]
def lu_case(theta: float, t_s: float):
    """EOB Lu-177 activity (Bq) per mg of ELEMENT Lu at atom fraction theta."""
    sc = c.lu_direct()
    sc["theta176"] = theta
    sc["mass_mg"] = 1.0
    a = c.lu_atoms(sc)
    n = c.lu_network(sc).advance([a["n175"], a["n176"], 0, 0], t_s, True)
    return n[2] * sc["lam177"], a, n


def sigma_maxwell(theta: float, T_K: float = 311.15) -> float:
    """Capture cross section (b) per lutetium ATOM averaged over the Maxwell
    FLUX at T_K: (sqrt(pi)/2) sqrt(293.15/T) [theta g s176 + (1-theta) s175].
    A beam of a Maxwell spectrum is attenuated with this value, not with the
    2200 m/s one; g carries the 0.141 eV resonance of Lu-176."""
    k = math.sqrt(math.pi) / 2.0 * math.sqrt(293.15 / T_K)
    s176, s175 = c.xsd("Lu-176")[0], c.xsd("Lu-175")[0]
    return k * (theta * m.lu176_g() * s176 + (1.0 - theta) * s175)


def thin_limit_mg_cm2(theta: float, x: float = 0.1) -> float:
    """Areal density (mg of ELEMENT per cm2) at which a perpendicular beam of
    thermal neutrons meets N sigma = x (x = 0.1: about ten per cent absorbed)."""
    return (x * m.element_weight("Lu")
            / (c.NA * sigma_maxwell(theta) * c.BARN) * 1e3)
# [end: solve]


def main():
    r = Report()
    t = 7 * c.DAY
    need = 5.0e12                                      # Bq at EOB, the WE 25-1 size
    rows = []
    base = None
    for th in c.reg("enrichment_cases")["lu176"]:
        a_mg, a, n = lu_case(th, t)
        if base is None:
            base = a_mg
        rows.append([th, a_mg / 1e9, a_mg / base, th / c.reg("enrichment_cases")["lu176"][0],
                     need / a_mg, thin_limit_mg_cm2(th)])
    r.line("Lutetium target, 7 d in the trap, per mg of element Lu")
    r.table(["theta176", "A_EOB GBq/mg", "vs natural", "theta ratio",
             "mg for 5 TBq", "N s=0.1 mg/cm2"], rows,
            [".5f", ".4g", ".2f", ".2f", ".4g", ".4g"])
    r.line("vs natural includes Lu-175 ingrowth; theta ratio is the atom ratio;")
    r.line("N s = atoms per cm2 x cross section averaged over the Maxwell flux")
    r.line("(311 K, with g of Lu-176, Lu-175 included); perpendicular beam")
    r.line()
    # ytterbium
    yb = c.reg("enrichment_cases")["yb176"]
    rows = []
    for th in yb:
        sc = c.yb_scenario()
        sc["th176"] = th
        sc["mass_mg"] = 1000.0
        a = c.yb_atoms(sc)
        n = c.yb_network(sc).advance([a["n176"], 0, 0, 0, 0, 0], sc["t_irr"], True)
        rows.append([th, n[2] * sc["lam177"] / 1e9, n[2] * sc["lam177"] / 1e9
                     / (c.yb_atoms(dict(sc, th176=yb[0]))["n176"] and 1.0)])
    base = rows[0][1]
    for x in rows:
        x[2] = x[1] / base
    r.line("Ytterbium target, 1 g of element Yb, 7 d in the trap")
    r.table(["theta176", "A_EOB GBq", "vs natural"], rows,
            [".5f", ".4g", ".2f"])
    r.line("Yb-174 held at the Chapter 25 value; the carrier effect of the")
    r.line("neighbours is in the carrier lesson, not here")
    r.line()
    nat = [("Lu-175", data.abundance("Lu-175")), ("Lu-176", data.abundance("Lu-176"))]
    r.line("Natural Lu: the product comes from the minor isotope")
    for k, v in nat:
        r.kv(f"abundance of {k}", v, ".5f")
    r.kv("Lu-176 atoms per Lu-175 atom", nat[1][1] / nat[0][1], ".5f")
    r.save("companion/ch25/expected/l_e_enrich.txt")
    # numbers quoted in the lesson text: burn-out sensitivity and ingrowth gain
    q = Report()
    q.line("Sensitivity of F (K = N_el lam p F) to sigma(Lu-177), 7 d")
    f_ref = None
    for sig in (1000.0, 2000.0, 500.0):
        sc = c.lu_direct(sigma177=sig)
        pp, bb = sc["r176"] * (1 - sc["bm"]), sc["r176"]
        aa = sc["lam177"] + sc["burn"]
        f_val = float(m.two_step(1.0, pp, bb, aa, t)) / pp
        f_ref = f_val if f_ref is None else f_ref
        q.kv(f"sigma {sig:.0f} b: F (s), change in K", f_val, ".4g",
             f"s {100 * (f_val / f_ref - 1):+.1f} %")
    sc = c.lu_direct()
    sc["theta176"] = data.abundance("Lu-176")
    sc["mass_mg"] = 1.0
    a_n = c.lu_atoms(sc)
    with_in = c.lu_network(sc).advance([a_n["n175"], a_n["n176"], 0, 0], t, True)[2]
    no_in = c.lu_network(sc, False).advance([a_n["n175"], a_n["n176"], 0, 0], t, True)[2]
    q.line()
    q.line("Natural Lu, 7 d: Lu-175 ingrowth switched on and off")
    q.kv("A with ingrowth / A without, minus 1", 100 * (with_in / no_in - 1), ".2f", "%")
    # the two constants of A(theta) = K [theta + kappa (1 - theta)], per mg
    k_full = lu_case(1.0, t)[0]                       # theta = 1: K
    a_zero = lu_case(0.0, t)[0]                       # theta = 0: K kappa
    q.line()
    q.line("A_EOB(theta) = K [theta + kappa (1 - theta)], 1 mg element Lu, 7 d")
    q.kv("K (theta = 1)", k_full / 1e9, ".4g", "GBq/mg")
    q.kv("K kappa (theta = 0, Lu-175 only)", a_zero / 1e9, ".4g", "GBq/mg")
    q.kv("kappa", a_zero / k_full, ".4g")
    q.save("companion/ch25/expected/l_e_enrich2.txt")


if __name__ == "__main__":
    main()
