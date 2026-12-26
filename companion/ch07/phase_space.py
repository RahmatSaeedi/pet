"""Lesson b-phase: phase-space quantities for thermal neutrons.

Speed at 0.0253 eV, neutron density n = phi/v for the ANL benchmark
thermal fluxes of the HRR (core average and flux-trap average, BOL LEU),
reaction rate and mean free paths in light water (Lamarsh Table II.3 and
Table 5.2 values).
"""
from __future__ import annotations

import math

from common import data, element, model, moderator
from homayoun.report import Report


# [start: solve]
def solve():
    e0 = 0.0253                                   # eV
    mn = data.constant("m_n_c2_MeV") * 1e6         # eV
    c = data.constant("c_m_per_s")
    v = c * math.sqrt(2.0 * e0 / mn)               # m/s
    kt = e0 / data.constant("k_B_eV_per_K")        # K
    anl = data.reg("hrr_anl.flux_leu_bol")         # ANL, 1/(cm2 s)
    phi, phi_trap = anl[3], anl[4]                 # core, trap (thermal)
    g = model.maxwell_factor()                     # v0/vbar = sqrt(pi)/2
    vbar = v * 100.0 / g                           # mean speed, cm/s
    n = phi / vbar                                 # 1/cm3 (n = phi/vbar)
    w = element("H2O")
    sa0 = w["N"] * w["sigma_a"]                    # 1/cm at 2200 m/s
    ss0 = w["N"] * w["sigma_s"]
    sa_bar = moderator("H2O")["sigma_a_cm"]        # Maxwellian average
    rate = sa_bar * phi_trap                       # absorptions/(cm3 s)
    rate_w = sa0 * v * 100.0 * phi_trap / vbar     # Sa(v0) n v0 (Westcott)
    lam_s, lam_a = 1.0 / ss0, 1.0 / sa0
    lam_tr = 3.0 * moderator("H2O")["D_cm"]
    n_mol = w["N"] * 1e24                          # molecules/cm3
    t_s = 1.0 / (v * 100.0 * ss0)                  # s between scatterings
    return dict(v=v, T=kt, phi=phi, n=n, phi_trap=phi_trap, vbar=vbar,
                n_trap=phi_trap / vbar, sa0=sa0, sa_bar=sa_bar,
                ratio=sa_bar / sa0, rate=rate, rate_w=rate_w, lam_s=lam_s,
                lam_a=lam_a, lam_tr=lam_tr, n_mol=n_mol, ss0=ss0, t_s=t_s,
                life0=1.0 / (v * 100.0 * sa0), life_bar=1.0 / (vbar * sa_bar))
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.kv("speed at 0.0253 eV", s["v"], ".1f", "m/s")
    r.kv("temperature with kT = 0.0253 eV", s["T"], ".2f", "K")
    r.kv("Maxwellian mean speed vbar", s["vbar"] / 100.0, ".1f", "m/s")
    r.line("HRR LEU BOL, ANL benchmark thermal flux (< 0.625 eV)")
    r.kv("core average", s["phi"], ".4e", "1/(cm2 s)")
    r.kv("  density n = phi/vbar", s["n"], ".3e", "1/cm3")
    r.kv("flux-trap average", s["phi_trap"], ".4e", "1/(cm2 s)")
    r.kv("  density n = phi/vbar", s["n_trap"], ".3e", "1/cm3")
    r.kv("  phi_th = n v0", s["n_trap"] * s["v"] * 100.0, ".4e",
         "1/(cm2 s)")
    r.kv("water molecules per cm3", s["n_mol"], ".3e", "1/cm3")
    r.kv("trap neutrons per molecule", s["n_trap"] / s["n_mol"], ".2e")
    r.kv("trap neutrons per mm3", s["n_trap"] / 1000.0, ".2e")
    r.line()
    r.line("Light water")
    r.kv("Sigma_s at 2200 m/s (Table II.3)", s["ss0"], ".3f", "1/cm")
    r.kv("time between scatterings", s["t_s"], ".3e", "s")
    r.kv("Sigma_a at 2200 m/s (Table II.3)", s["sa0"], ".4f", "1/cm")
    r.kv("Sigma_a thermal average (5.2)", s["sa_bar"], ".4f", "1/cm")
    r.kv("ratio (Maxwellian factor)", s["ratio"], ".4f")
    r.kv("sqrt(pi)/2", model.maxwell_factor(), ".4f")
    r.kv("absorption rate, Sa_bar phi", s["rate"], ".3e", "1/(cm3 s)")
    r.kv("absorption rate, Sa(v0) n v0", s["rate_w"], ".3e", "1/(cm3 s)")
    r.kv("lifetime 1/(v0 Sa(v0))", s["life0"], ".3e", "s")
    r.kv("lifetime 1/(vbar Sa_bar)", s["life_bar"], ".3e", "s")
    r.kv("scattering mean free path", s["lam_s"], ".3f", "cm")
    r.kv("absorption mean free path", s["lam_a"], ".1f", "cm")
    r.kv("transport mean free path 3D", s["lam_tr"], ".2f", "cm")
    r.save("companion/ch07/expected/phase_space.txt")


if __name__ == "__main__":
    main()
