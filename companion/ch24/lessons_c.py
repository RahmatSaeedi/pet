"""Chapter 24, group c (displacement damage): outputs of lessons
c-collision, c-nrt, c-dpa and the plot data of figures ch24-damage and
ch24-dpa-xs.

    python companion/ch24/lessons_c.py
"""
from __future__ import annotations

import numpy as np

from common import R, Report, write_csv, model, endf, edges, chi, \
    core_fast_spectrum, ds2_year, ANL_G1_LOW_EV

ED = R("materials24.displacement_energy_eV")
MAT = {"Al-27": (13, "Al"), "Fe-56": (26, "Fe"), "Ni-58": (28, "Ni"), "Be-9": (4, "Be")}


def bin_at(e: float) -> int:
    return int(np.searchsorted(edges(), e) - 1)


def collision() -> Report:
    nd = endf()
    r = Report()
    r.line("Lesson c-collision: energy given to the struck nucleus")
    i = bin_at(1.0e6)
    e = model.bin_centres(edges())[i]
    r.kv("bin centre near 1 MeV", e / 1e6, ".4f", "MeV")
    rows = []
    for name in ("Be-9", "Al-27", "Fe-56", "Ni-58"):
        a = nd[name]["AWR"]
        f = model.t_max_factor(a)
        a1 = nd[name]["a1"][i]
        rows.append([name, a, f, f * e / 1e3, f * e / 2e3,
                     model.mean_recoil_elastic(e, a, a1) / 1e3, a1])
    r.table(["nuclide", "AWR", "4a/(1+a)^2", "Tmax keV", "iso keV",
             "aniso keV", "a1"], rows,
            ["", ".3f", ".4f", ".1f", ".1f", ".1f", ".3f"])
    r.line("iso: mean recoil T_max/2 (isotropic CM); aniso: T_max (1 - a1)/2")
    return r


def nrt_table() -> Report:
    r = Report()
    r.line("Lesson c-nrt: damage energy and displacements per recoil (NRT)")
    for name in ("Al-27", "Fe-56"):
        z, el = MAT[name]
        a = endf()[name]["AWR"] * 1.008665
        r.kv(f"{el}: E_L = 86.93 Z^(7/3)", model.lindhard_el(z), ".0f", "eV")
        r.kv(f"{el}: k (Lindhard)", model.lindhard_k(z, a), ".4f")
        r.kv(f"{el}: E_d", ED[el], ".0f", "eV")
    rows = []
    for t in (0.05e3, 0.1e3, 1e3, 10e3, 50e3, 100e3, 1e6):
        z, el = MAT["Al-27"]
        a = endf()["Al-27"]["AWR"] * 1.008665
        td = float(model.damage_energy(t, z, a))
        rows.append([t / 1e3, t / model.lindhard_el(z), td / 1e3,
                     td / t, float(model.kinchin_pease(t, ED[el])),
                     float(model.nrt(td, ED[el]))])
    r.line("Aluminium recoils")
    r.table(["T keV", "eps", "T_dam keV", "T_dam/T", "N_KP", "N_NRT"], rows,
            [".2f", ".4f", ".3f", ".3f", ".1f", ".1f"])
    # a 10 keV neutron on aluminium: head-on and mean recoil (review R1-M7)
    nd = endf()["Al-27"]
    a_al = nd["AWR"] * 1.008665
    th = model.t_max_factor(nd["AWR"]) * 1.0e4
    r.kv("10 keV neutron on Al: head-on T", th / 1e3, ".3f", "keV")
    r.kv("  N_NRT head-on", float(model.nu_nrt(th, 13, a_al, ED["Al"])), ".1f")
    r.kv("  mean N_NRT (isotropic CM)",
         model.elastic_damage(1.0e4, nd["AWR"], 13, a_al, ED["Al"], []), ".1f")
    # where the Lindhard partition stops: about 25 Z^(4/3) A keV (R1-S3)
    ch = chi(); eg = edges()
    for name in ("Al-27", "Be-9"):
        z, el = MAT[name]
        a_m = endf()[name]["AWR"] * 1.008665
        lim = 25.0 * z ** (4.0 / 3.0) * a_m * 1e3
        fac = model.t_max_factor(endf()[name]["AWR"])
        e_n = lim / fac
        frac = float(ch[eg[:-1] >= e_n].sum() / ch.sum()) if e_n < eg[-1] else 0.0
        r.kv(f"{el}: Lindhard limit 25 Z^(4/3) A", lim / 1e6, ".2f", "MeV")
        r.kv(f"{el}: head-on T at 20 MeV", fac * 20.0, ".2f", "MeV")
        r.kv(f"{el}: neutron energy for head-on T = limit", e_n / 1e6, ".2f", "MeV")
        r.kv(f"{el}: fission neutrons above it", frac, ".4f")
    return r


def dpa_xs() -> tuple[Report, dict]:
    nd = endf(); eg = edges(); ch = chi()
    r = Report()
    r.line("Lesson c-dpa: displacement cross sections (ENDF/B-VIII.0, NRT)")
    out = {}
    i = bin_at(1.0e6)
    rows = []
    for name in ("Al-27", "Fe-56", "Ni-58"):
        z, el = MAT[name]
        a = nd[name]["AWR"] * 1.008665
        d = model.dpa_xs(nd[name], eg, z, a, ED[el])
        di = model.dpa_xs(nd[name], eg, z, a, ED[el], anisotropic=False)
        out[name] = d
        avg = float(np.sum(d["total"] * ch) / ch.sum())
        avgi = float(np.sum(di["total"] * ch) / ch.sum())
        share = float(np.sum(d["elastic"] * ch) / np.sum(d["total"] * ch))
        rows.append([name, nd[name]["sigma_el_b"][i], d["total"][i], avg, avgi, share])
    r.table(["nuclide", "s_el(1MeV) b", "s_d(1MeV) b", "fis avg b", "iso avg b",
             "el share"], rows, ["", ".3f", ".0f", ".0f", ".0f", ".3f"])
    r.line("s_d in barn x displacements; fis avg: weighted with the U-235")
    r.line("thermal-fission spectrum (ENDF/B-VIII.0 PFNS, Chapter 6 data)")
    # hand check at 1 MeV for Al
    a = nd["Al-27"]["AWR"]
    e = model.bin_centres(eg)[i]
    tm = model.mean_recoil_elastic(e, a, nd["Al-27"]["a1"][i])
    r.kv("Al hand check: mean T at bin", tm / 1e3, ".2f", "keV")
    td = float(model.damage_energy(tm, 13, a * 1.008665))
    r.kv("Al hand check: T_dam(mean T)", td / 1e3, ".2f", "keV")
    r.kv("Al hand check: N_NRT(mean T)", float(model.nrt(td, ED["Al"])), ".0f")
    r.kv("Al: s_el x N(mean T)", nd["Al-27"]["sigma_el_b"][i] * float(model.nrt(td, ED["Al"])), ".0f", "b")
    r.kv("Al: exact elastic mean (bin)", out["Al-27"]["elastic"][i], ".0f", "b")
    # arc-dpa: spectrum-averaged efficiency against NRT
    fe = R("materials24.arcdpa_fe")
    c_al = R("materials24.arcdpa_c_al")
    for name, el, b, c in (("Fe-56", "Fe", fe["b"], fe["c"]), ("Al-27", "Al", -1.0, c_al)):
        z = MAT[name][0]
        a_m = nd[name]["AWR"] * 1.008665
        nu = (lambda x, z=z, a_m=a_m, el=el, b=b, c=c:
              model.nu_arc(x, z, a_m, ED[el], b, c))
        d_arc = model.dpa_xs(nd[name], eg, z, a_m, ED[el], nu=nu)
        ratio = float(np.sum(d_arc["total"] * ch) / np.sum(out[name]["total"] * ch))
        r.kv(f"{el}: arc-dpa / NRT, fission avg", ratio, ".3f")
    # Al: b is a placeholder of the evaluation (studied range -1.5 to -0.2)
    z = MAT["Al-27"][0]
    a_m = nd["Al-27"]["AWR"] * 1.008665
    for b in (-1.5, -0.5, -0.2):
        nu = (lambda x, b=b: model.nu_arc(x, z, a_m, ED["Al"], b, c_al))
        d_arc = model.dpa_xs(nd["Al-27"], eg, z, a_m, ED["Al"], nu=nu)
        ratio = float(np.sum(d_arc["total"] * ch) / np.sum(out["Al-27"]["total"] * ch))
        r.kv(f"Al: arc-dpa / NRT, fission avg, b = {b}", ratio, ".3f")
    # continuum inelastic (MT91), left out of s_d: upper estimate (R1-S4)
    # recoil taken as in an isotropic elastic collision (q = 0), which
    # overstates the energy given to the nucleus
    ec = model.bin_centres(eg)
    for name in ("Al-27", "Fe-56"):
        z, el = MAT[name]
        a = nd[name]["AWR"]; a_m = a * 1.008665
        sc = np.array(nd[name]["sigma_cont_b"])
        ub = np.array([sc[k] * model.elastic_damage(e, a, z, a_m, ED[el], [])
                       if sc[k] > 0 else 0.0 for k, e in enumerate(ec)])
        sh = float(np.sum(ub * ch) / np.sum((out[name]["total"] + ub) * ch))
        r.kv(f"{el}: continuum inelastic, upper share of fis avg s_d", sh, ".4f")
    return r, out


def dpa_rate(sd: dict) -> Report:
    s = core_fast_spectrum("bol")
    eg = edges()
    y = ds2_year()
    r = Report()
    r.line("Lesson c-dpa: dpa rate in the HRR core (ANL BOL core average)")
    r.kv("ANL group 1 (> 5.531 keV)", s["phi_g1"], ".4e", "n/(cm2 s)")
    r.kv("1/E amplitude phi_e (ANL g2)", s["phi_e"], ".4e", "per lethargy")
    r.kv("1/E part 5.531 keV - 1 MeV", float(s["slow"].sum()), ".4e")
    r.kv("fission-shaped part", float(s["fission"].sum()), ".4e")
    f01 = model.fraction_above(eg, s["total"], 1.0e5)
    f1 = model.fraction_above(eg, s["total"], 1.0e6)
    r.kv("share of group 1 above 0.1 MeV", f01, ".4f")
    r.kv("share of group 1 above 1 MeV", f1, ".4f")
    r.kv("phi(E > 0.1 MeV)", f01 * s["phi_g1"], ".4e", "n/(cm2 s)")
    r.kv("phi(E > 1 MeV)", f1 * s["phi_g1"], ".4e", "n/(cm2 s)")
    rows = []
    for name in ("Al-27", "Fe-56", "Ni-58"):
        rate = model.dpa_rate(sd[name]["total"], s["total"])
        rows.append([name, rate, rate * 86400, rate * 86400 * y["fpd_per_year"],
                     rate / (f01 * s["phi_g1"]) * 1e21, rate / (f1 * s["phi_g1"]) * 1e21])
    r.table(["nuclide", "dpa/s", "dpa/FPD", "dpa/a", "per 1e21 >0.1", "per 1e21 >1"],
            rows, ["", ".3e", ".4f", ".3f", ".3f", ".3f"])
    r.kv("CDR year (DS-II hot cycle)", y["fpd_per_year"], ".1f", "FPD")
    cycles = y["discharge_pct"] / y["step_pct"]
    fpd_res = cycles * y["fpd_per_cycle"]
    rate_al = model.dpa_rate(sd["Al-27"]["total"], s["total"])
    r.kv("cycles to discharge (50 % / 4.114 %)", cycles, ".2f")
    r.kv("fuel residence at power", fpd_res, ".0f", "FPD")
    r.kv("Al cladding dpa over residence", rate_al * 86400 * fpd_res, ".2f", "dpa")
    # share of the Al dpa from below 0.1 MeV and from the 1/E part
    al = sd["Al-27"]["total"]
    lo = eg[:-1] < 1.0e5
    r.kv("Al dpa share from E < 0.1 MeV", float(np.sum((al * s["total"])[lo]) / np.sum(al * s["total"])), ".4f")
    r.kv("Al dpa share from the 1/E part", float(np.sum(al * s["slow"]) / np.sum(al * s["total"])), ".4f")
    return r


def plots(sd: dict) -> None:
    eg = edges()
    ec = model.bin_centres(eg)
    write_csv("diagrams/data/ch24-dpa-xs.csv", ["E_MeV", "al", "fe", "al_el"],
              [[e / 1e6, a, f, ae] for e, a, f, ae in
               zip(ec, sd["Al-27"]["total"], sd["Fe-56"]["total"], sd["Al-27"]["elastic"])
               if e > 1.0e4])
    t = np.logspace(1, 6, 120)
    a_al = endf()["Al-27"]["AWR"] * 1.008665
    a_fe = endf()["Fe-56"]["AWR"] * 1.008665
    write_csv("diagrams/data/ch24-damage.csv", ["T_keV", "kp_al", "nrt_al", "nrt_fe"],
              [[x / 1e3, float(model.kinchin_pease(x, ED["Al"])),
                float(model.nu_nrt(x, 13, a_al, ED["Al"])),
                float(model.nu_nrt(x, 26, a_fe, ED["Fe"]))] for x in t])


if __name__ == "__main__":
    collision().save("companion/ch24/expected/l_collision.txt")
    nrt_table().save("companion/ch24/expected/l_nrt.txt")
    rep, sd = dpa_xs()
    rep.save("companion/ch24/expected/l_dpa_xs.txt")
    dpa_rate(sd).save("companion/ch24/expected/l_dpa_rate.txt")
    plots(sd)
