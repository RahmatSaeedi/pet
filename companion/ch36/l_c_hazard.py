"""Lesson sec-ch36-c-hazard: what is at stake in a 10 MW pool reactor:
fission rate, end-of-cycle inventory of four nuclides, decay power, stored
sensible energy, and the unshielded dose rate of one spent element.
Output: expected/l_c_hazard.txt"""
import math
import numpy as np
import common as c
from common import Report, data, m


# [start: solve]
def inventories(T_s):
    F = c.fission_rate()
    out = {}
    for nuc, unit_t in (("I-131", "d"), ("Cs-137", "y"), ("Sr-90", "y"),
                        ("Mo-99", "h")):
        lam = math.log(2) / data.half_life(nuc, "s")
        y = c.cumulative_yield(nuc)
        out[nuc] = (y, m.saturation_fraction(lam, T_s),
                    m.saturation_activity(F, y, lam, T_s))
    return F, out


def stored():
    c13, m13 = c.ch13_common(), c.ch13_model()
    th = c13.thermal()
    Tf, Tc = m13.steady_temps(c.P_NOM, th)
    return th, Tf, Tc, m.stored_energy(th.Cf, Tf - th.Tin), \
        m.stored_energy(th.Cc, Tc - th.Tin)


def bare_element(r_m=1.0):
    """Air kerma rate, Gy/h, of one bare spent element after one day:
    Chapter 32's sum over the photon lines (owner), inverse square."""
    k1 = c.text_number(32, "l_g_spent.txt", "1 d", 4)
    return k1 / r_m ** 2


def bare_element_mean_energy(r_m=1.0):
    """Shortcut: all photons at the mean energy (check only)."""
    S = c.hv(32, "spent.photons_per_s_per_element.cooling_1_d")
    Pw = c.hv(32, "spent.photon_power_per_element.cooling_1_d")
    E = m.mean_photon_energy_J(Pw, S)
    mu_en = c.hv(35, "nist.mu_en_rho_air.0p6MeV")
    return E / m.MEV_J, m.bare_kerma_rate(S, E, mu_en, r_m) * 3600.0
# [end: solve]


def main():
    r = Report()
    T = c.ch22().T1
    F, inv = inventories(T)
    r.kv("fission rate (Ch 32)", F, ".3e", "1/s")
    r.kv("cycle length (Ch 14 via Ch 22)", T / 86400.0, ".2f", "d")
    r.line()
    r.table(["nuclide", "yield", "fraction of saturation", "activity (Bq)"],
            [[k, v[0], v[1], v[2]] for k, v in inv.items()],
            ["s", ".4f", ".4f", ".3e"])
    r.line()
    P0 = c.P_NOM
    w = c.ch22()
    d0 = w.ratio(np.array([0.0]))[0]
    r.kv("decay power at shutdown", d0 * P0 / 1e3, ".1f", "kW")
    th, Tf, Tc, Ef, Ec = stored()
    r.kv("fuel node temperature", Tf, ".1f", "C")
    r.kv("coolant node temperature", Tc, ".1f", "C")
    r.kv("sensible energy above inlet, fuel", Ef / 1e6, ".2f", "MJ")
    r.kv("sensible energy above inlet, coolant", Ec / 1e6, ".2f", "MJ")
    r.kv("both as seconds of full power", m.seconds_of_power(Ef + Ec, P0),
         ".3f", "s")
    e60 = w.energy(60.0)
    r.kv("decay energy in the first 60 s", e60 / 1e6, ".1f", "MJ")
    r.kv("that energy over the stored energy", e60 / (Ef + Ec), ".1f")
    r.line()
    k1 = bare_element(1.0)
    E_mev, k_mean = bare_element_mean_energy(1.0)
    r.kv("mean photon energy, spent element 1 d", E_mev, ".4f", "MeV")
    r.kv("bare element, air kerma rate at 1 m", k1, ".1f", "Gy/h")
    r.kv("same at 2 m", k1 / 4.0, ".1f", "Gy/h")
    r.kv("shortcut with the mean energy", k_mean, ".1f", "Gy/h")
    r.kv("shortcut over the line sum", k_mean / k1, ".3f")
    r.line()
    lad = [("100 kW", 1e5), ("10 MW", 1e7), ("3000 MW", 3e9)]
    r.table(["core", "I-131 Bq", "decay kW t=0", "1 h", "1 d"],
            [[n, inv["I-131"][2] * P / P0] + [w.ratio(np.array([t]))[0] * P / 1e3
             for t in (0.0, 3600.0, 86400.0)] for n, P in lad],
            ["", ".2e", ".4g", ".3g", ".3g"])
    r.save(c.out("l_c_hazard"))


if __name__ == "__main__":
    main()
