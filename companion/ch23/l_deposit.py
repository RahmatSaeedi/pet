"""Lessons sec-ch23-c-deposit and sec-ch23-c-materials: from the energy
fluence rate to W/g (eq-ch23-q-psi), mu versus mu_en, and the material
dependence of mu_en/rho (NIST, mixture rule) with the teaching spectrum.

    python companion/ch23/l_deposit.py
"""
from common import Report, d23, model, save, write_csv
from photons import muen, spectrum, spectrum_avg


def main() -> None:
    rep = Report()
    e, phi = 1.25, 1.0e13
    psi = e * phi
    mw = muen("water", e)
    mt = muen("water", e, "mu")
    rep.line("One line of 1.25 MeV photons in water (hand calculation)")
    rep.kv("photon flux phi_gamma", phi, ".3e", "1/(cm2 s)")
    rep.kv("energy fluence rate psi", psi, ".3e", "MeV/(cm2 s)")
    rep.kv("mu/rho (water)", mt, ".5f", "cm2/g")
    rep.kv("mu_en/rho (water)", mw, ".5f", "cm2/g")
    rep.kv("mu_en/mu (kept fraction)", mw / mt, ".4f")
    rep.kv("q = psi mu_en/rho", model.heating_from_energy_flux(psi, mw), ".5f", "W/g")
    rep.kv("q with mu/rho (wrong)", model.heating_from_energy_flux(psi, mt), ".5f", "W/g")
    save(rep, "l_deposit")
    rep = Report()
    mats = ["water", "Al", "Fe", "Cu", "MoO3", "TeO2", "Lu2O3", "U", "mix"]
    za = d23()["photon"]["z_over_a"]
    rep.line("mu_en/rho relative to water (NIST; compounds by mass fractions)")
    rows = []
    for m in mats:
        r = [m] + [muen(m, x) / muen("water", x) for x in (0.1, 0.5, 1.25, 3.0)]
        r.append(spectrum_avg(m) / spectrum_avg("water"))
        rows.append(r)
    rep.table(["material", "0.1 MeV", "0.5", "1.25", "3.0", "spectrum"], rows,
              ["", ".3f", ".3f", ".3f", ".3f", ".3f"])
    rep.line()
    rep.line("Compton picture: electrons per gram, Z/A relative to water")
    rows = [[k, float(za[k]), float(za[k]) / float(za["water"])]
            for k in ("Al", "Cu", "Mo", "Te", "Lu", "U")]
    rep.table(["element", "Z/A", "ratio"], rows, ["", ".4f", ".3f"])
    es, ws = spectrum()
    rep.kv("teaching spectrum E (MeV)", " ".join(f"{x:g}" for x in es))
    rep.kv("energy fractions", " ".join(f"{x:g}" for x in ws))
    rep.kv("water, spectrum average", spectrum_avg("water"), ".5f", "cm2/g")
    save(rep, "l_materials")
    ee = [float(x) for x in d23()["photon"]["energies_MeV"]]
    write_csv("mu-en", ["E", "water", "Al", "Cu", "MoO3", "TeO2", "Lu2O3"],
              [[x] + [muen(m, x) for m in ("water", "Al", "Cu", "MoO3", "TeO2", "Lu2O3")]
               for x in ee])


if __name__ == "__main__":
    main()
