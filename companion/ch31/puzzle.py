"""The puzzle of Chapter 31: a closed aluminium body with a thin layer of water
inside, seen with thermal neutrons and with photons (0.5 MeV and 100 keV).
Output: expected/puzzle.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, data
from l_h_extra import lamarsh_tot


# [start: pump]
def through(mu_al, mu_w, t_al, t_w):
    """Fractions of a narrow beam that pass the metal and the water layer."""
    return math.exp(-mu_al * t_al), math.exp(-mu_w * t_w)
# [end: pump]


def coefficients():
    rho_w = data.reg("materials06.water_density_20C")
    rho_al = data.reg("materials06.density_Al")
    hi = data.nuclear()["photon_attenuation"]["mu_rho_cm2_g"]
    lo = data.nuclear()["photon_100keV"]["mu_rho_cm2_g"]
    return {"neutron": (lamarsh_tot("Al"), lamarsh_tot("H2O")),
            "photon 0.5 MeV": (hi["Al"][0] * rho_al, hi["water"][0] * rho_w),
            "photon 100 keV": (lo["Al"] * rho_al, lo["water"] * rho_w)}


def main():
    r = c.reg("puzzle")
    t_al, t_w = r["al_total_cm"], r["water_film_cm"]
    rep = Report()
    rep.line(f"Body: {t_al:g} cm Al in all, water layer {t_w:g} cm")
    rows = []
    for nm, (a, w) in coefficients().items():
        ta, tw = through(a, w, t_al, t_w)
        rows.append([nm, a, w, ta, tw, 1 - tw, w * t_w / a])
    rep.table(["beam", "Al 1/cm", "water 1/cm", "T metal", "T water", "removed", "Al equal cm"], rows,
              ["s", ".4f", ".4f", ".4f", ".4f", ".4f", ".3f"])
    rep.line("T water: signal behind the layer over the signal beside it")
    rep.line("Al equal: aluminium that removes as much as the water layer")
    rep.save("companion/ch31/expected/puzzle.txt")


if __name__ == "__main__":
    main()
