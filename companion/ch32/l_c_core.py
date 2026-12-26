"""Lesson c: the core as a source of neutrons and photons (10 MW benchmark).
Everything is read by name: P, fissions per joule (register), nu-bar and the
PFNS (Ch 6 data), the photon balance per fission (Ch 23 output), the ANL
core-average flux (Ch 10 register), the core-edge fast flux (Ch 24 output)."""
import common as c
import model as m
from homayoun import data

r = c.Report()
P = float(data.reg("hrr.power")) * 1e6
fpj = float(data.reg("hrr.fissions_per_joule"))
nubar = float(data.nuclear()["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]["value"])
# [start: rates]
F = m.fission_rate(P, fpj)                 # fissions/s
S_n = nubar * F                            # neutrons born per s
# [end: rates]
r.kv("power", P / 1e6, ".1f", "MW")
r.kv("fissions per joule (benchmark)", fpj, ".3e")
r.kv("fission rate F", F, ".4e", "1/s")
r.kv("nu-bar (U-235 thermal, Ch 6)", nubar, ".4f")
r.kv("neutrons born per second", S_n, ".4e", "1/s")
r.kv("per MW", S_n / 10, ".4e", "1/s/MW")
E, chi = c.pfns()
r.kv("mean fission-neutron energy", m._trapz(chi * E, E) / m._trapz(chi, E), ".3f", "MeV")
r.line()
r.line("share of fission neutrons above an energy (PFNS, Ch 6 data)")
rows = [[x, m.fraction_above(E, chi, x)] for x in (0.1, 1.0, 2.0, 5.0, 10.2445)]
r.table(["E MeV", "fraction"], rows, [".4f", ".3e"])
Vc = c.printed("companion/ch23/expected/l_core_source.txt", "core volume")
r.line()
r.kv("core volume (Ch 23)", Vc, ".0f", "cm3")
r.kv("neutron source density, average", S_n / Vc, ".3e", "1/(cm3 s)")
r.line()
f = "companion/ch23/expected/l_capture_budget.txt"
egp = c.printed(f, "prompt fission gammas EGP")
egd = c.printed(f, "delayed fission gammas EGD")
cap = c.printed(f, "capture gammas in the core")
born = c.printed(f, "photons born in the core")
outs = c.printed(f, "photons outside the core (H capture)")
r.line("photon energy per fission, from Chapter 23 (MeV)")
r.table(["part", "MeV/fission", "MW at F"],
        [["prompt EGP", egp, egp * F * m.MEV_J / 1e6],
         ["delayed EGD", egd, egd * F * m.MEV_J / 1e6],
         ["capture, core", cap, cap * F * m.MEV_J / 1e6],
         ["born in core", born, born * F * m.MEV_J / 1e6],
         ["outside (H capture)", outs, outs * F * m.MEV_J / 1e6]],
        ["", ".3f", ".4f"])
r.line()
phi_g1 = float(data.reg("hrr_anl.flux_leu_bol")[0])
r.kv("ANL core-average flux E>5.531 keV", phi_g1, ".4e", "n/(cm2 s)")
phi_edge = c.printed("companion/ch24/expected/l_concrete.txt", "phi(E > 0.1 MeV) at the core edge")
r.kv("fast flux E>0.1 MeV at core edge (Ch 24)", phi_edge, ".4e", "n/(cm2 s)")
r.kv("edge / core-average (different cut)", phi_edge / phi_g1, ".3f")
r.line()
# the core as if all its photons came from one bare point: a ceiling
Egam = 1.0
E_a, mu_a = c.air()
k = born * F * m.mu_en_air(Egam, E_a, mu_a) / (4 * 3.141592653589793 * 1e4) * m.MEV_J * 1e3 * 3600
r.kv("bare-point ceiling of the core photons", k, ".2e", "Gy/h at 1 m")
r.line("(mu_en at 1 MeV; no fuel, no water in the way: a ceiling, not a rate)")
r.save(c.out("l_c_core"))
