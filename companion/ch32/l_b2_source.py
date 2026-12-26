"""Lesson b2: from activity to photons per second and an air-kerma rate.
Hand case F-18 (511 keV) first; then the table for every nuclide of the book."""
import common as c
import model as m

E, mu = c.air()
r = c.Report()

# [start: hand]
yf = m.photons_per_Bq(c.lines("F-18"))
mu511 = m.mu_en_air(0.511, E, mu)
flux_1m = yf * 1.0e6 / (4 * 3.141592653589793 * 100.0 ** 2)  # /cm2/s/MBq
G = c.gamma_K("F-18")
# [end: hand]
r.line("F-18, 1 MBq, point source in air, r = 1 m (hand case)")
r.kv("photons per decay (511 keV line)", yf, ".4f")
r.kv("mu_en/rho of air at 0.511 MeV", mu511, ".5f", "cm2/g")
r.kv("photon flux at 1 m per MBq", flux_1m, ".4f", "1/(cm2 s)")
r.kv("air kerma rate constant", G, ".4f", "uGy m2/(MBq h)")
r.line()

rows = []
order = ["F-18", "C-11", "Ga-68", "Cu-64", "Zr-89", "Tc-99m", "Mo-99", "I-131",
         "Lu-177", "Co-60", "Na-24", "Ar-41", "N-16", "Mn-56", "Al-28"]
for n in order:
    ln = c.lines(n)
    rows.append([n, c.nuc()[n]["half_life_s"], m.photons_per_Bq(ln),
                 m.energy_per_decay_keV(ln), c.gamma_K(n)])
r.table(["nuclide", "T1/2 s", "photons/decay", "keV/decay", "Gamma_K"],
        rows, ["", ".5g", ".4f", ".1f", ".4f"])
cs = c.gamma_K("Ba-137m") * 0.9469945
r.line()
r.kv("Cs-137 (Ba-137m x 0.9470)", cs, ".4f", "uGy m2/(MBq h)")
r.line("Gamma_K = sum y E (mu_en/rho)_air / (4 pi), uGy m2/(MBq h)")
chk = [[n, m.energy_per_decay_keV(c.lines(n)), c.nuc()[n]["mean_photon_keV"]]
       for n in ("N-16", "Ar-41", "Co-60", "Na-24", "Ga-68", "I-131", "Lu-177")]
r.line()
r.line("completeness: line sum against the ENDF mean photon energy (keV)")
r.table(["nuclide", "sum y E", "ENDF mean", "ratio"],
        [[a, b, d, b / d] for a, b, d in chk], ["", ".1f", ".1f", ".4f"])
r.line()
r.line("against NISTIR 7092, Table 3 (bare point source, photons above 30 keV);")
r.line("same formula there, but mu_tr in place of mu_en, and other line data")
pub = c.data.nuclear()["nistir7092"]["gamma_delta"]
own = {"Co-57": c.gamma_K("Co-57"), "Cs-137": cs, "Co-60": c.gamma_K("Co-60")}
r.table(["nuclide", "here", "NIST", "here / NIST - 1"],
        [[n, own[n], pub[n] / 1e3, f"{own[n] / (pub[n] / 1e3) - 1:+.2%}"] for n in own],
        ["", ".5f", ".5f", ""])
r.save(c.out("l_b2_source"))
