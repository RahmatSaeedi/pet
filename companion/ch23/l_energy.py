"""Lesson sec-ch23-b-energy: where the energy of one U-235 fission goes
(ENDF/B-VIII.0 MF1/MT458), which part is deposited where, and the check
against the benchmark's direct-moderator-heating fraction f_d = 0.045.

    python companion/ch23/l_energy.py
"""
from common import Report, data, fission_energy, save


def main() -> None:
    e = fission_energy()
    rep = Report()
    rep.line("Energy release of one thermal U-235 fission (ENDF/B-VIII.0 MT458)")
    rows = [("fragments EFR", e["EFR"], "fuel meat (um)"),
            ("prompt neutrons ENP", e["ENP"], "moderator (cm)"),
            ("delayed neutrons END", e["END"], "moderator (cm)"),
            ("prompt gammas EGP", e["EGP"], "everywhere (10-20 cm)"),
            ("delayed gammas EGD", e["EGD"], "everywhere (10-20 cm)"),
            ("delayed betas EB", e["EB"], "fuel meat (mm)"),
            ("neutrinos ENU", e["ENU"], "escape")]
    er = e["ER"]
    rep.table(["carrier", "MeV", "share of ER", "where"],
              [[n, v, (v / er if "ENU" not in n else 0.0), w] for n, v, w in rows],
              ["", ".4f", ".4f", ""])
    rep.kv("ER (total less neutrinos)", er, ".3f", "MeV")
    rep.kv("sum of the six recoverable parts", sum(v for n, v, w in rows[:-1]), ".3f", "MeV")
    photons = e["EGP"] + e["EGD"]
    rep.kv("photons from fission EGP + EGD", photons, ".3f", "MeV")
    rep.kv("photon share of ER", photons / er, ".4f")
    rep.kv("prompt share of fission photons", e["EGP"] / photons, ".4f")
    local = e["EFR"] + e["EB"]
    rep.kv("local (fragments + betas) share", local / er, ".4f")
    neut = e["ENP"] + e["END"]
    rep.kv("neutron kinetic energy share", neut / er, ".4f")
    save(rep, "l_energy")
    rep = Report()
    fd = float(data.reg("hrr_safety13.moderator_direct_heating"))
    rep.line("Benchmark check: energy deposited directly in the moderator")
    rep.kv("f_d (ANL assumption)", fd, ".4f")
    rep.kv("neutron share (all in water)", neut / er, ".4f")
    rep.kv("photon share left for water", fd - neut / er, ".4f")
    rep.kv("as a fraction of fission photons", (fd - neut / er) / (photons / er), ".3f")
    save(rep, "l_energy_fd")
    rep = Report()
    fpj_endf = 1.0 / (er * 1.602176634e-13)
    fpj = float(data.reg("hrr.fissions_per_joule"))
    rep.line("Energy per fission behind the benchmark convention")
    rep.kv("fissions per joule from ER", fpj_endf, ".4e", "1/J")
    rep.kv("benchmark convention", fpj, ".4e", "1/J")
    rep.kv("implied energy per fission", 1.0 / (fpj * 1.602176634e-13), ".2f", "MeV")
    rep.kv("difference to ER", 1.0 / (fpj * 1.602176634e-13) - er, ".2f", "MeV")
    p = float(data.reg("hrr.power")) * 1e6
    rep.kv("fission rate at 10 MW (benchmark)", p * fpj, ".4e", "1/s")
    save(rep, "l_energy_conv")


if __name__ == "__main__":
    main()
