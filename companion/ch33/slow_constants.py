"""Slow-neutron constants of a mixture from its composition (lessons f2, f4).

  Sigma_a2 = 0.8862 sum N_i sigma_a,i(2200 m/s)      Maxwell average of a 1/v
             absorber at 293.6 K (0.8862 = sqrt(pi)/2);
  D        = 1 / (3 sum N_i sigma_tr,i),
             sigma_tr = sigma_s,free (1 - 2/(3A)),   sigma_s,free = sigma_s,bound (A/(A+1))^2
             for every element except hydrogen.
Hydrogen bound in water is not a free atom, so its sigma_tr is not computed: it
is the value that gives back D = 0.16 cm of water (Lamarsh and Baratta, Table
5.2, already in the book's data) after the oxygen is taken out.

Inputs: sigma_a and sigma_s,bound of Sears 1992 (data: neutron_xs.elements and
shielding_xs.slow_neutron33), atomic weights of the book.  The heavy atoms are
taken as free; D is good to some 15 %, Sigma_a2 to some 5 %."""
from __future__ import annotations

import math

from common import m
from homayoun import data

WATER = {"H": 0.111898, "O": 0.888102}
WESTCOTT = math.sqrt(math.pi) / 2


def element(sym):
    """(sigma_a, sigma_s_bound) in barn, 2200 m/s."""
    e = data.nuclear()["neutron_xs"]["elements"].get(sym) or m.xs_data()["slow_neutron33"]["elements"][sym]
    return float(e["sigma_a"]), float(e["sigma_s_bound"])


def weight(sym):
    v = data.nuclear()["atomic_weight"].get(sym)
    return float(v["value"] if v else m.xs_data()["slow_neutron33"]["elements"][sym]["atomic_weight"])


def number_density(w, rho, sym):
    """Atoms per barn cm."""
    return rho * w * m.NA * 1e-24 / weight(sym)


# [start: solve]
def sigma_tr_heavy(sym):
    A = weight(sym) / 1.008665
    return element(sym)[1] * (A / (A + 1)) ** 2 * (1 - 2 / (3 * A))


def sigma_tr_hydrogen():
    D_water = data.nuclear()["diffusion_data"]["moderators_20C"]["H2O"]["D_cm"]
    N_H, N_O = (number_density(WATER[s], 1.0, s) for s in ("H", "O"))
    return (1 / (3 * D_water) - N_O * sigma_tr_heavy("O")) / N_H


def constants(frac, rho):
    """frac: mass fractions.  Returns D (cm), Sigma_a2 (1/cm), kappa (1/cm) and
    the part of Sigma_a2 that belongs to hydrogen."""
    N = {s: number_density(w, rho, s) for s, w in frac.items()}
    tr = {s: sigma_tr_hydrogen() if s == "H" else sigma_tr_heavy(s) for s in N}
    ab = {s: WESTCOTT * N[s] * element(s)[0] for s in N}
    D = 1 / (3 * sum(N[s] * tr[s] for s in N))
    Sa = sum(ab.values())
    return {"D": D, "sig_a": Sa, "kappa": math.sqrt(Sa / D), "sig_a_H": ab.get("H", 0.0), "abs": ab}
# [end: solve]
