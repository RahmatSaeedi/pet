"""Chapter 19, group b: where fission energy goes, the volumetric heat source
on three volume bases, and the spatial shape of the source.

Outputs: expected/l_energy.txt, l_density.txt, l_shape.txt; plot data
diagrams/data/ch19-energy.csv.
"""
from __future__ import annotations

import math
import os

from c19 import (R, ROOT, Report, write_csv, model, plate, ch06, ch08_thermal_share,
                 fission, ch15, core_energy)


def energy():
    comp, sf, sg = fission()
    er = comp["ER"]
    r = Report()
    r.line("U-235 thermal fission: energy components (ENDF/B-VIII.0 MT458)")
    rows = [["fragments (EFR)", comp["EFR"], comp["EFR"] / er, "in the meat"],
            ["prompt neutrons (ENP)", comp["ENP"], comp["ENP"] / er, "water"],
            ["delayed neutrons (END)", comp["END"], comp["END"] / er, "water"],
            ["prompt gammas (EGP)", comp["EGP"], comp["EGP"] / er, "spread"],
            ["delayed gammas (EGD)", comp["EGD"], comp["EGD"] / er, "spread"],
            ["delayed betas (EB)", comp["EB"], comp["EB"] / er, "mostly plate"]]
    r.table(["component", "MeV", "of E_R", "stops in"], rows, ["", ".3f", ".4f", ""])
    r.kv("recoverable E_R (no neutrinos)", er, ".3f", "MeV")
    r.kv("neutrinos (ENU), lost", comp["ENU"], ".2f", "MeV")
    r.kv("total ET", comp["ET"], ".3f", "MeV")
    lo, hi = model.deposit_bounds(comp)
    r.kv("plate share, fragments only", lo, ".4f")
    r.kv("plate share, all but neutron KE", hi, ".4f")
    ec = core_energy()
    r.kv("with the capture gammas (Ch 23)", ec, ".2f", "MeV")
    nk = comp["ENP"] + comp["END"]
    r.kv("plate share, fragments only, of this", comp["EFR"] / ec, ".4f")
    r.kv("plate share, all but neutron KE, of this", (ec - nk) / ec, ".4f")
    r.kv("neutron KE, of this", nk / ec, ".4f")
    fd = R("hrr_safety13.moderator_direct_heating")
    r.kv("ANL assumption 1 - f_d", 1 - fd, ".4f")
    r.kv("ANL f_d in MeV per fission", fd * er, ".2f", "MeV")
    r.kv("gammas + betas, MeV", comp["EGP"] + comp["EGD"] + comp["EB"], ".2f", "MeV")
    share_gb = (fd * er - comp["ENP"] - comp["END"]) / (comp["EGP"] + comp["EGD"] + comp["EB"])
    r.kv("share of gamma+beta to water (ANL)", share_gb, ".3f")
    # how far the carriers go: electrons (Katz-Penfold range, 0.01-2.5 MeV)
    # and 0.6 MeV photons (NIST mu/rho, Chapter 2 data)
    from homayoun import data as hd
    rho = {"Al": R("water13.al_density"), "meat": R("hrr_safety13.meat_density_leu"),
           "water": 0.993}
    r.line("electron range R = 0.412 E^n g/cm2, n = 1.265 - 0.0954 ln E")
    rows = []
    for E in (0.5, 1.0, 2.0):
        n = 1.265 - 0.0954 * math.log(E)
        Rg = 0.412 * E ** n
        rows.append([E, Rg, Rg / rho["meat"] * 10, Rg / rho["Al"] * 10, Rg / rho["water"] * 10])
    r.table(["E MeV", "g/cm2", "meat mm", "Al mm", "water mm"], rows,
            [".1f", ".4f", ".3f", ".3f", ".2f"])
    pa = hd.nuclear()["photon_attenuation"]
    i6 = pa["energies_MeV"].index(0.6)
    mu_al = pa["mu_rho_cm2_g"]["Al"][i6] * rho["Al"]
    mu_w = pa["mu_rho_cm2_g"]["water"][i6] * rho["water"]
    r.kv("0.6 MeV photon: mean free path Al", 1 / mu_al, ".2f", "cm")
    r.kv("0.6 MeV photon: mean free path water", 1 / mu_w, ".2f", "cm")
    tp = R("hrr.plate_thickness") / 10
    r.kv("share interacting in one plate (normal)", 1 - math.exp(-mu_al * tp), ".4f")
    r.save("companion/ch19/expected/l_energy.txt")
    write_csv("diagrams/data/ch19-energy.csv", ["part", "MeV"],
              [[1, comp["EFR"]], [2, comp["EB"]], [3, comp["EGP"] + comp["EGD"]],
               [4, comp["ENP"] + comp["END"]], [5, comp["ENU"]]])


def density():
    p = plate()
    comp, sf, sg = fission()
    er = comp["ER"]
    r = Report()
    Vp = 2 * p.a * p.w * p.H
    r.kv("fuel plates (21 x 23 + 4 x 17)", p.n_plates, "d")
    r.kv("meat volume of one plate", Vp * 1e6, ".3f", "cm3")
    r.kv("meat volume of the core", p.V_meat * 1e6, ".0f", "cm3")
    rf = model.fission_rate(p.P, er)
    r.kv("fission rate, E_R", rf, ".4e", "1/s")
    r.kv("fission rate, benchmark 3.1e10/J", p.P * R("hrr.fissions_per_joule"), ".4e", "1/s")
    r.kv("fission density rate in the meat", rf / (p.V_meat * 1e6), ".4e", "1/(cm3 s)")
    q_all = model.q3_mean(p.P, 1.0, p.V_meat)
    q_pl = model.q3_mean(p.P, 1 - p.fd, p.V_meat)
    r.kv("q''' meat basis, all power", q_all * 1e-6, ".1f", "W/cm3")
    r.kv("q''' meat basis, plate share", q_pl * 1e-6, ".1f", "W/cm3")
    # plate basis (meat + clad over the meat footprint)
    Vplate = p.n_plates * (2 * p.a + 2 * p.c) * p.w * p.H
    r.kv("q''' plate basis, all power", p.P / Vplate * 1e-6, ".1f", "W/cm3")
    # cell basis: homogenized elements of 7.7 x 8.1 x 60 cm
    n_el = R("hrr.n_standard") + R("hrr.n_control")
    Vcell = n_el * 7.7 * 8.1 * 60.0
    qcell = p.P / Vcell
    r.kv("elements in the core", n_el, "d")
    r.kv("q''' cell basis (7.7 x 8.1 x 60)", qcell, ".1f", "W/cm3")
    r.kv("meat / cell volume ratio", p.V_meat * 1e6 / Vcell, ".4f")
    RL = R("hrr_control15.peaking_leu_separate")["None"][2]
    fz = R("hrr_control15.axial_peak_cosine")
    f50 = R("hrr_control15.axial_peak_rods50_factor")
    anl = R("hrr_control15.peak_power_density_leu")["SFE-1"]
    r.kv("cell basis x RxL (BOL) x 1.31", qcell * RL * fz, ".0f", "W/cm3")
    r.kv("same x 1.15 (rods 50 %)", qcell * RL * fz * f50, ".0f", "W/cm3")
    r.kv("ANL Table 22 SFE-1 rods out, 50 %", f"{anl['rods100']}, {anl['rods50']}", "", "W/cm3")
    r.kv("meat basis x RxL x 1.31", q_all * 1e-6 * RL * fz, ".0f", "W/cm3")
    # surface heat flux and linear power
    qs_all = q_all * p.a
    qs_pl = q_pl * p.a
    r.kv("q'' = q''' a, all power", qs_all * 1e-4, ".2f", "W/cm2")
    r.kv("q'' = q''' a, plate share", qs_pl * 1e-4, ".2f", "W/cm2")
    r.kv("Ch 15 mean heat flux (all power)", ch15()["qmean_all"] * 1e-4, ".2f", "W/cm2")
    r.kv("power of one plate", p.P / p.n_plates, ".0f", "W")
    r.kv("q' of one plate, all power", p.P / p.n_plates / (p.H * 100), ".1f", "W/cm")
    r.kv("q' of one plate, plate share", p.P * (1 - p.fd) / p.n_plates / (p.H * 100), ".1f", "W/cm")
    # second route: from the flux
    c6 = ch06()
    bu = sum(R("hrr.bol_burnup_map_pct")) / len(R("hrr.bol_burnup_map_pct")) / 100.0
    th = ch08_thermal_share()
    q_flux_fresh = model.q3_from_flux(c6["N235"], sf, c6["phi_core"], er, 1.0)
    r.kv("mean BOL burnup of the map", bu, ".3f")
    r.kv("thermal share of fissions (Ch 8)", th, ".4f")
    r.kv("N235 sigma_f phi E_R, fresh meat", q_flux_fresh, ".0f", "W/cm3")
    q_flux = q_flux_fresh * (1 - bu) / th
    r.kv("x (1 - burnup) / thermal share", q_flux, ".0f", "W/cm3")
    r.kv("ratio to the meat-basis mean", q_flux / (q_all * 1e-6), ".3f")
    r.line("where the ratio comes from (research/ch19-montecarlo, A-378)")
    fac = R("ch19.core_estimates")["flux_route"]
    for k, v in fac.items():
        r.kv("  " + k, v, ".3f")
    r.kv("product of the six", math.prod(fac.values()), ".3f")
    r.line("the step of the reader: cell basis 150 W/cm3, all power")
    r.kv("  heat density of the meat", 150 * Vcell / (p.V_meat * 1e6) * (1 - p.fd), ".0f", "W/cm3")
    r.kv("heat equation: 899 over 107", q_pl * 1e-6 / qcell, ".2f")
    r.save("companion/ch19/expected/l_density.txt")


def shape():
    p = plate()
    r = Report()
    # the meat Sigma_a printed in Ch 6's table (row 'meat'), read by name
    sa = None
    with open(os.path.join(ROOT, "companion/ch06/expected/we4_meat.txt"), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("meat   "):
                sa = float(line.split()[1])
    t_half = p.a * 100
    r.kv("meat Sigma_a, 2200 m/s (Ch 6)", sa, ".3f", "1/cm")
    r.kv("meat half-thickness", t_half, ".4f", "cm")
    r.kv("Sigma_a a (optical half-thickness)", sa * t_half, ".4f")
    r.kv("1 - exp(-Sigma_a a)", 1 - math.exp(-sa * t_half), ".4f")
    from scipy.special import expn
    tau = sa * t_half
    two = 2 * math.exp(-tau) / (1 + math.exp(-2 * tau))
    iso = 2 * expn(2, tau) / (1 + expn(2, 2 * tau))
    r.kv("centre/surface, two normal beams", two, ".4f")
    r.kv("centre/surface, isotropic, both faces", iso, ".4f")
    r.kv("eps = surface/centre - 1, isotropic", 1 / iso - 1, ".4f")
    sep = R("hrr_control15.peaking_leu_separate")
    hom = R("hrr_control15.peaking_leu_homogenized")
    r.line("ANL LEU BOL peaking (radial, local, R x L), separate regions")
    rows = [[k, v[0], v[1], v[2]] for k, v in sep.items()]
    r.table(["case", "radial", "local", "R x L"], rows, ["", ".3f", ".3f", ".3f"])
    r.kv("homogenized model, limiting SFE-1", hom["None"][2], ".3f")
    q_pl = model.q3_mean(p.P, 1 - p.fd, p.V_meat) * 1e-6
    fz = R("hrr_control15.axial_peak_cosine")
    RL = sep["None"][2]
    r.kv("q''' at the hot spot, meat basis", q_pl * RL * fz, ".0f", "W/cm3")
    # model power map from Ch 15: first data row
    with open(os.path.join(ROOT, "companion/ch15/expected/l_powermap.txt"), encoding="utf-8") as fh:
        lines = fh.readlines()
    first = lines[3].split()
    r.kv("Ch 15 model: hottest element", first[0], "")
    r.kv("  its burnup (% U-235)", float(first[1]), ".0f")
    r.kv("  its R x L", float(first[6]), ".3f")
    r.save("companion/ch19/expected/l_shape.txt")


if __name__ == "__main__":
    energy()
    density()
    shape()
