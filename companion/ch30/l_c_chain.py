"""Lesson sec-ch30-c-chain: from photon to ionisation current in the teaching
well chamber (eq-ch30-I-chamber). Prints the Tc-99m and F-18 chains line by
line and the check of the geometry integral by brute force.

    python companion/ch30/l_c_chain.py
"""
import math

import numpy as np

import common as c
import lib_c as lc
import model as m
from common import Report

SAVE = "companion/ch30/expected/l_c_chain.txt"


def brute_g(z0: float, n_rho: int = 400, n_z: int = 500) -> float:
    """G = integral dV / (4 pi r^2) over the gas annulus, by a double midpoint
    sum in (rho, z): no use of the closed form in rho."""
    w = lc.well()
    a, b, ln = w["r_in_cm"], w["r_out_cm"], w["length_cm"]
    rho = a + (np.arange(n_rho) + 0.5) * (b - a) / n_rho
    z = (np.arange(n_z) + 0.5) * ln / n_z
    rr, zz = np.meshgrid(rho, z, indexing="ij")
    f = 2.0 * math.pi * rr / (4.0 * math.pi * (rr ** 2 + (zz - z0) ** 2))
    return float(f.sum() * (b - a) / n_rho * ln / n_z)


def main() -> None:
    rep = Report()
    rho = lc.rho_gas()
    g = lc.g_at(lc.z_centre())
    wmm = lc.wall_mm()
    rep.kv("argon density rho", rho, ".5f", "g/cm3")
    rep.kv("W (ion pair, argon)", lc.w_ar(), ".1f", "eV")
    rep.kv("G, closed form in rho", g, ".4f", "cm")
    rep.kv("G, brute-force 2-D sum", brute_g(lc.z_centre()), ".4f", "cm")
    rep.line()
    rep.line("line     E/keV  P/decay  mu_en/rho  T_wall  absorbed   eV/decay")
    for nuc in ("Tc-99m", "F-18"):
        rep.line(f"{nuc}")
        for e, p in lc.photons(nuc):
            tw = m.wall_transmission(e, wmm)
            ab = m.chamber_absorbed(e, g, rho)
            ev = p * e * 1000.0 * tw * ab
            rep.line(f"{'':5s}{e:9.1f}{p:9.4f}{m.mu_en_ar(e):11.5f}{tw:8.4f}"
                     f"{ab:11.3e}{ev:11.2f}")
        k = lc.k_resp(nuc)
        rep.kv("  K = e/W x eV/decay x 1e6", k, ".4f", "pA/MBq")
    ratio = lc.k_resp("F-18") / lc.k_resp("Tc-99m")
    rep.kv("K(F-18)/K(Tc-99m)", ratio, ".3f")
    rep.save(SAVE)


if __name__ == "__main__":
    main()
