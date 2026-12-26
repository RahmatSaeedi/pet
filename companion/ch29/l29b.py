"""Lessons 1-3: the size of things, the energy slice, the window foils."""
from __future__ import annotations

import setup29 as s
from setup29 import Report, m


def first() -> dict:
    p = m.beam_power(s.I_F18, s.E0)
    o = {"power 18 MeV x 50 uA W": p, "spot area cm2": s.AREA,
         "mean flux W/cm2": p / s.AREA, "axis flux W/cm2": s.FB * p / s.AREA,
         "protons per s": s.I_F18 * m.protons_per_uC()}
    for mat, rho in (("water", 1.0), ("Ni", s.RHO_EL["Ni"]),
                     ("Zn", s.RHO_EL["Zn"]), ("copper", s.RHO_EL["Cu"]),
                     ("N2", s.Rg("target29.nitrogen_density_1atm"))):
        o[f"range 18 MeV in {mat} mm"] = m.csda(18.0, mat) / rho * 10
    return o


def slices(n_edges=(18, 15, 12, 9, 6, 3)) -> list:
    """O-18 water, slice by slice: thickness, share of power and yield."""
    th = s.TH_O18 / s.M_H2O
    tot = m.thick_yield("O-18(p,n)F-18", "water", th, 3, 18, s.RX_F18)
    out = []
    for a, b in zip(n_edges[:-1], n_edges[1:]):
        y = m.thick_yield("O-18(p,n)F-18", "water", th, b, a, s.RX_F18)
        out.append((a, b, m.rho_t(a, b, "water") * 10, y, y / tot))
    return out


def marginal(e: float) -> tuple[float, float, float]:
    sg = m.sigma_at(e, "O-18(p,n)F-18", s.RX_F18)
    sp = m.S_at(e, "water")
    return sg, sp, m.NA * s.TH_O18 / s.M_H2O * sg * m.MB / sp


def foils() -> dict:
    tm = s.foil_mass()
    e1 = m.energy_after(s.E0, tm, "copper")
    e2 = m.energy_after(e1, tm, "copper")
    f2 = m.energy_after(s.E0, 2 * tm, "Fe")
    o = {"foil mg/cm2": tm * 1e3, "S copper 18": m.S_at(18, "copper"),
         "E1": e1, "E2": e2, "E2 with iron": f2,
         "P foil1 W": s.I_F18 * (s.E0 - e1), "P foil2 W": s.I_F18 * (e1 - e2),
         "P water W": s.I_F18 * e2}
    q = s.FB * o["P foil1 W"] / (s.AREA * 1e-4)
    o["foil axis flux W/m2"] = q
    o["foil, helium one side of each: dT K"] = q / s.Rg("target29.helium_h")
    al = {}
    for el, (ei, eo) in s.windows().items():
        t = m.rho_t(s.E0, ei, "Al")
        al[el] = (t, t / s.RHO_EL["Al"] * 10, s.I_SOLID * (s.E0 - ei))
        o[f"Al degrader to {ei} for {el} mm"] = al[el][1]
        o[f"  power left there at 20 uA W"] = al[el][2]
        o[f"degrader W {el}"] = al[el][2]
    return o


if __name__ == "__main__":
    r = Report()
    for k, v in first().items():
        r.kv(k, v, ".5g")
    r.table(["from", "to", "mm water", "Y", "share"],
            [list(x) for x in slices()], ["g", "g", ".3f", ".3e", ".3f"])
    r.table(["E", "sigma", "S", "dY/dE"],
            [[e, *marginal(e)] for e in (17.26, 15, 12, 10, 8, 6, 5, 4)],
            ["g", ".1f", ".2f", ".3e"])
    for k, v in foils().items():
        r.kv(k, v, ".5g")
    r.save("companion/ch29/expected/l_b.txt")
