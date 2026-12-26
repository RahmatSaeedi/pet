"""Chapter 2 lessons (sec-ch02-c-attenuation, sec-ch02-c-coincidence):
photons as quanta, the photoelectric share of attenuation in the crystals,
and the light budget of a scintillator.

(1) E = hc / lambda for the 511 keV photon and for the scintillation light
    of LSO and BGO (emission peaks, LBNL library, tag b).
(2) Photoelectric (plus coherent) share: Compton attenuation per gram is
    proportional to Z/A. Oxygen at 511 keV is taken as pure Compton, so the
    Compton part of another element is mu/rho(O) x (Z/A)/(Z/A)_O; the rest
    of that element's mu/rho is mostly photoelectric. A teaching estimate.
(3) Light budget: photons per 511 keV, their energy, the share of 511 keV
    that becomes light, and the number of photoelectrons N_pe implied by an
    energy resolution (FWHM/E = 2.3548 / sqrt(N_pe) if photoelectron
    statistics alone set the width).
"""
from __future__ import annotations

import math

import model
import photons
from inputs import data
from homayoun.report import Report


def z_over_a(el: str) -> float:
    pa = data.nuclear()["photon_attenuation"]
    aw = data.nuclear()["atomic_weight"][el]["value"]
    return pa["atomic_number"][el] / aw


# [start: solve]
def solve():
    hc = data.constant("hc_eV_nm")                       # eV nm
    mec2 = 1000.0 * data.constant("me_c2_MeV")            # keV
    lam_511 = hc / (mec2 * 1000.0)                        # nm
    peak = data.reg("pet_materials.emission_peak_nm")
    ly = data.reg("pet_materials.light_yield_per_MeV")
    tau = data.reg("pet_materials.decay_time_ns")
    light = {}
    for x in ("LSO", "BGO"):
        e_ph = hc / peak[x]                               # eV per photon
        n = ly[x] * mec2 / 1000.0                         # photons per 511
        light[x] = (e_ph, n, n * e_ph / 1000.0 / mec2, tau[x])
    compt_o = photons.mu_rho_511("O")
    share = {}
    for el in ("Si", "Ge", "Lu", "Bi"):
        c = compt_o * z_over_a(el) / z_over_a("O")
        share[el] = (photons.mu_rho_511(el), c, photons.mu_rho_511(el) - c)
    w_lso, mr_lso, _ = photons.crystal_mu(
        photons.LSO, data.reg("pet_materials.density_LSO"))
    w_bgo, mr_bgo, _ = photons.crystal_mu(
        photons.BGO, data.reg("pet_materials.density_BGO"))
    pe_lso = w_lso["Lu"] * share["Lu"][2] / mr_lso
    pe_bgo = (w_bgo["Bi"] * share["Bi"][2] + w_bgo["Ge"] * share["Ge"][2]) \
        / mr_bgo
    res = data.reg("pet_scanners.dmi_energy_resolution")
    n_pe = (model.FWHM_PER_SIGMA / res) ** 2
    return lam_511, light, share, pe_lso, pe_bgo, res, n_pe
# [end: solve]


def main():
    lam_511, light, share, pe_lso, pe_bgo, res, n_pe = solve()
    r = Report()
    r.line("Photons as quanta: E = h c / lambda")
    r.kv("wavelength of a 511 keV photon", lam_511 * 1000.0, ".3f", "pm")
    r.table(["crystal", "E light eV", "photons/511", "light/511 keV",
             "decay ns"],
            [[x, v[0], v[1], v[2], v[3]] for x, v in light.items()],
            ["s", ".3f", ".0f", ".3f", "d"])
    r.line("light/511 keV = energy carried away as visible light")
    r.line()
    r.line("Photoelectric share at 511 keV (Compton part scaled by Z/A")
    r.line("from oxygen, taken as pure Compton)")
    r.table(["element", "mu/rho", "Compton", "rest", "rest share"],
            [[el, v[0], v[1], v[2], v[2] / v[0]] for el, v in share.items()],
            ["s", ".4f", ".4f", ".4f", ".2f"])
    r.kv("photoelectric share in LSO", pe_lso, ".3f")
    r.kv("photoelectric share in BGO", pe_bgo, ".3f")
    k_lu = data.nuclear()["photon_attenuation"]["k_edge_MeV"]["Lu"] * 1000
    r.kv("Lu K-shell binding energy", k_lu, ".2f", "keV")
    r.kv("K photoelectron energy, Lu", 510.999 - k_lu, ".1f", "keV")
    r.line()
    r.kv("energy resolution (Discovery MI)", 100 * res, ".2f", "% FWHM")
    r.kv("photoelectrons N_pe if Poisson only", n_pe, ".0f")
    r.kv("N_pe / LSO light photons", n_pe / light["LSO"][1], ".3f")
    r.kv("LSO light within 10 ns", 1 - math.exp(-10 / light["LSO"][3]), ".3f")
    r.kv("time for 95 % of the light, LSO / BGO",
         f"{-math.log(0.05) * light['LSO'][3]:.0f} / "
         f"{-math.log(0.05) * light['BGO'][3]:.0f}", "", "ns")
    r.save("companion/ch02/expected/quanta.txt")


if __name__ == "__main__":
    main()
