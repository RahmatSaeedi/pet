"""Lesson sec-ch18-b-counters: efficiency of BF3 and He-3 tubes versus
neutron energy, the 1/v counting of density, and the wall effect
(eq-ch18-eff, eq-ch18-eff-thin).

    python companion/ch18/l_counters.py
"""
import math

import numpy as np

from common import K_B_J, Report, csv, model, save, sigma_a, t18


def main() -> None:
    rep = Report()
    g = t18("gas_tubes")
    d, t_k, length = g["diameter_cm"], g["temperature_K"], g["active_length_cm"]
    n_bf3 = model.gas_density(g["bf3_pressure_kPa"] * 1e3, t_k, K_B_J)
    n_b10 = n_bf3 * g["b10_fraction"]
    n_he3 = model.gas_density(g["he3_pressure_kPa"] * 1e3, t_k, K_B_J)
    s_b, s_he = sigma_a("B-10"), sigma_a("He-3")
    rep.line("Converter nuclei per cm3 and macroscopic cross section at 0.0253 eV")
    rows = [["BF3 (B-10 nuclei)", g["bf3_pressure_kPa"], n_b10, s_b, n_b10 * s_b * 1e-24],
            ["He-3", g["he3_pressure_kPa"], n_he3, s_he, n_he3 * s_he * 1e-24]]
    rep.table(["gas", "p kPa", "N per cm3", "sigma b", "Sigma 1/cm"], rows,
              ["s", ".0f", ".4e", ".0f", ".4f"])
    rep.line()
    rep.line(f"Intrinsic efficiency, tube diameter {d} cm (1/v cross section)")
    rep.line("diam = chord through the axis; beam = average over a broad beam")
    energies = [0.0253, 0.1, 1.0, 10.0, 100.0, 1000.0]
    rows, csv_rows = [], []
    for e in energies:
        eb_d = model.tube_efficiency(n_b10, s_b, d, e)
        eb_b = model.tube_efficiency_beam(n_b10, s_b, d, e)
        eh_d = model.tube_efficiency(n_he3, s_he, d, e)
        eh_b = model.tube_efficiency_beam(n_he3, s_he, d, e)
        rows.append([e, eb_d, eb_b, eh_d, eh_b])
    rep.table(["E eV", "BF3 diam", "BF3 beam", "He3 diam", "He3 beam"], rows,
              [".4g", ".4f", ".4f", ".4f", ".4f"])
    for e in np.logspace(-3, 3, 61):
        csv_rows.append([e, model.tube_efficiency_beam(n_b10, s_b, d, e),
                         model.tube_efficiency_beam(n_he3, s_he, d, e)])
    csv("eff", ["E_eV", "bf3", "he3"], csv_rows)
    rep.line()
    # sensitivity to a broad perpendicular beam: projected area x beam efficiency
    area = d * length
    for name, n, s in (("BF3", n_b10, s_b), ("He-3", n_he3, s_he)):
        eps = model.tube_efficiency_beam(n, s, d)
        rep.kv(f"{name}: counts/s per n/(cm2 s) (beam)", eps * area, ".2f")
    rep.kv("projected area d x L", area, ".1f", "cm2")
    rep.line()
    # wall effect, teaching Monte Carlo
    w = t18("wall_ranges")
    r = d / 2
    bins = np.linspace(0, 1000, 101)
    spectra = {}
    for name, e1, e2, r1, r2 in (
            ("BF3", 1472.3, 840.0, w["bf3_alpha_over_r"] * r, w["bf3_li_over_r"] * r),
            ("He-3", 572.5, 191.3, w["he3_p_over_r"] * r, w["he3_t_over_r"] * r)):
        dep = model.wall_effect_mc(r, e1, e2, r1, r2, w["mc_events"], w["seed"])
        q = e1 + e2
        full = float(np.mean(dep > 0.999 * q))
        below1 = float(np.mean(dep < 0.999 * e1))
        rep.kv(f"{name}: full-energy fraction", full, ".4f")
        rep.kv(f"{name}: share below E1 (lighter ptl)", below1, ".4f")
        rep.kv(f"{name}: share below the lower edge", float(np.mean(dep < 0.999 * min(e1, e2))), ".4f")
        h, _ = np.histogram(dep / q * 1000, bins=bins)
        spectra[name] = h / len(dep)
    csv("phs", ["x_permille", "bf3", "he3"],
        [[0.5 * (bins[i] + bins[i + 1]), spectra["BF3"][i], spectra["He-3"][i]]
         for i in range(len(bins) - 1)])
    save(rep, "l_counters")


if __name__ == "__main__":
    main()
