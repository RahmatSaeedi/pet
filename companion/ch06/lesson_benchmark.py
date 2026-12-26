"""Lesson f-composite: what the IAEA benchmark group fluxes say about the
spectrum. ANL BOL LEU core averages (hrr_anl.flux_leu_bol): fast group
(> 5.531 keV), middle group (0.625 eV - 5.531 keV), thermal group
(< 0.625 eV); trap average thermal. If the middle group is a 1/E flux, its
flux per unit lethargy is phi_2 / ln(E_hi/E_lo); if the thermal group is a
Maxwellian at the benchmark water temperature, n v0 = (sqrt(pi)/2)
sqrt(T0/T) phi_th. Their ratio is an estimate of f. The fast group is then
compared with what a 1/E law plus a fission tail joined at 1 MeV would give."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report
import lesson_spectrum


# [start: solve]
def solve():
    phi = inp.reg("hrr_anl.flux_leu_bol")
    phi1, phi2, phi_g, phi_trap = phi[0], phi[1], phi[3], phi[4]
    e_lo, e_hi = inp.reg("spectra06.anl_bounds_eV")
    t = inp.reg("hrr.water_temperature_benchmark") + 273.15
    t0, mult = inp.conv("T0_K"), inp.reg("spectra06.joining_kT")
    phi_epi = m.epi_per_lethargy(phi2, e_lo, e_hi)
    # (1) whole thermal group taken as a Maxwellian (too simple)
    naive = m.conventional_from_maxwell(phi_g, t, t0)
    # (2) the group also holds the joined 1/E tail below 0.625 eV
    sp = m.thermal_group_split(phi_g, phi_epi, e_lo, t, mult, t0)
    f_core = sp["phi_th"] / phi_epi
    # trap: same split, with the trap's teaching f (no phi_2 published)
    f_trap = inp.position("flux trap")["f"]
    trap = m.thermal_from_group_given_f(phi_trap, f_trap, e_lo, t, mult, t0)
    # fast flux that a 1/E law (5.531 keV - 1 MeV) + fission tail gives
    e = np.logspace(math.log10(e_hi), math.log10(2.0e7), 4001)
    s = lesson_spectrum.spectrum(dict(phi_th=sp["phi_th"], f=f_core), e, t)
    fast_model = m.trapz(s["epi"] + s["fission"], e)
    return dict(phi1=phi1, phi2=phi2, phi_g=phi_g, phi_trap=phi_trap,
                t=t, lu=math.log(e_hi / e_lo), phi_epi=phi_epi,
                naive=naive, f_naive=naive / phi_epi, split=sp,
                f_core=f_core, f_trap=f_trap, trap=trap,
                trap_naive=m.conventional_from_maxwell(phi_trap, t, t0),
                fast_model=fast_model,
                factor=m.conventional_from_maxwell(1.0, t, t0))
# [end: solve]


def main():
    s = solve()
    sp = s["split"]
    r = Report()
    r.line("ANL benchmark group fluxes (LEU, BOL, 10 MW), n/(cm2 s)")
    r.kv("core average, fast group phi_1", s["phi1"], ".4e")
    r.kv("core average, middle group phi_2", s["phi2"], ".4e")
    r.kv("core average, thermal group", s["phi_g"], ".4e")
    r.kv("trap average, thermal group", s["phi_trap"], ".4e")
    r.line()
    r.kv("lethargy width of the middle group", s["lu"], ".4f")
    r.kv("phi_epi = phi_2 / width (1/E law)", s["phi_epi"], ".4e")
    r.kv(f"n v0 / n vbar at {s['t']:.2f} K", s["factor"], ".4f")
    r.line("(1) whole thermal group = Maxwellian")
    r.kv("core: n v0", s["naive"], ".4e")
    r.kv("core: f", s["f_naive"], ".3f")
    r.kv("trap: n v0", s["trap_naive"], ".4e")
    r.line("(2) thermal group = Maxwellian + 1/E tail below 0.625 eV")
    r.kv("tail lethargy weight w (J, 5 kT)", sp["w"], ".4f")
    r.kv("core: tail w phi_epi", sp["tail"], ".4e")
    r.kv("core: tail share of the group", sp["tail"] / s["phi_g"], ".3f")
    r.kv("core: Maxwellian part phi_M", sp["phi_m"], ".4e")
    r.kv("core: phi_th = n_th v0", sp["phi_th"], ".4e")
    r.kv("core: f = phi_th / phi_epi", s["f_core"], ".3f")
    r.kv("core: bias of (1) in f", s["f_naive"] / s["f_core"] - 1, "+.3f")
    r.kv(f"trap: phi_th with f = {s['f_trap']:.0f}", s["trap"], ".4e")
    r.kv("trap: tail share of the group",
         1 - s["trap"] / s["factor"] / s["phi_trap"], ".3f")
    r.kv("trap: bias of (1) in phi_th", s["trap_naive"] / s["trap"] - 1,
         "+.3f")
    r.line()
    r.kv("fast flux > 5.531 keV, 1/E + fission tail", s["fast_model"], ".3e")
    r.kv("benchmark fast group phi_1", s["phi1"], ".3e")
    r.kv("benchmark / model", s["phi1"] / s["fast_model"], ".2f")
    r.save("companion/ch06/expected/lesson_benchmark.txt")


if __name__ == "__main__":
    main()
