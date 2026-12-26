"""Chapter 24, group i (concrete and the fluence ledger): outputs of lessons
i-concrete and i-ledger.

    python companion/ch24/lessons_i.py
"""
from __future__ import annotations

import math

import numpy as np

from common import R, Report, model, edges, core_fast_spectrum, ds2_year, endf, chi, data, position_phi_th

M_H2O = 18.015


def water_removal() -> float:
    """Sigma_R of water (1/cm) from the ANL-6000 element removal values."""
    wr = R("materials24.water_removal")
    n = R("materials06.water_density_20C") * model.N_A / M_H2O
    return n * (2 * wr["H_b"] + wr["O_b"]) * 1e-24


def concrete() -> Report:
    s = core_fast_spectrum("bol")
    eg = edges()
    y = ds2_year()
    phi0 = model.fraction_above(eg, s["total"], 1e5) * s["phi_g1"]
    sr = water_removal()
    yrs = R("ch24.concrete_years")
    t_s = yrs * y["fpd_per_year"] * 86400.0
    lim = R("materials24.concrete_field")["fluence_n_cm2"]
    r = Report()
    r.line("Lesson i-concrete: fast fluence reaching the pool wall (teaching)")
    r.kv("phi(E > 0.1 MeV) at the core edge", phi0, ".4e", "n/(cm2 s)")
    r.kv("water Sigma_R (ANL-6000 H, O)", sr, ".4f", "1/cm")
    r.kv("relaxation length 1/Sigma_R", 1 / sr, ".2f", "cm")
    r.kv(f"seconds at power in {yrs} years", t_s, ".4e", "s")
    rows = []
    for x in R("ch24.water_to_wall_cm"):
        ph = model.attenuated(phi0, x, 1 / sr)
        rows.append([x, ph, ph * t_s, ph * t_s / lim])
    r.table(["water cm", "phi >0.1 MeV", f"fluence {yrs} a", "/ 1e19"], rows,
            [".0f", ".3e", ".3e", ".2e"])
    x_eq = math.log(phi0 * t_s / lim) / sr
    r.kv("water that brings 40 a to 1e19", x_eq, ".1f", "cm")
    dec = R("materials24.concrete_attenuation")
    r.kv("concrete: one decade per", f"{dec[0]}-{dec[1]} cm")
    r.kv("water: one decade per", math.log(10) / sr, ".1f", "cm")
    return r


def ledger() -> Report:
    """Exposure of each damage measure per CDR year at the core average."""
    s = core_fast_spectrum("bol")
    eg = edges()
    y = ds2_year()
    t = y["fpd_per_year"] * 86400.0
    nd = endf()
    ed = R("materials24.displacement_energy_eV")
    phi01 = model.fraction_above(eg, s["total"], 1e5) * s["phi_g1"]
    phi1 = model.fraction_above(eg, s["total"], 1e6) * s["phi_g1"]
    al = model.dpa_xs(nd["Al-27"], eg, 13, nd["Al-27"]["AWR"] * 1.008665, ed["Al"])
    pos = R("spectra06.positions")
    phi_th = position_phi_th()       # trap, in-core: Ch 10; reflector, pneumatic: Ch 6
    r = Report()
    r.line("Lesson i-ledger: exposure per CDR year, core average unless named")
    r.kv("CDR year at power", y["fpd_per_year"], ".1f", "FPD")
    r.kv("fast fluence E > 0.1 MeV", phi01 * t, ".3e", "n/cm2")
    r.kv("fast fluence E > 1 MeV", phi1 * t, ".3e", "n/cm2")
    r.kv("ANL group 1 fluence (> 5.531 keV)", s["phi_g1"] * t, ".3e", "n/cm2")
    r.kv("dpa in aluminium (NRT)", model.dpa_rate(al["total"], s["total"]) * t, ".3f")
    for p, ph in zip(pos, phi_th):
        r.kv(f"thermal fluence, {p}", ph * t, ".3e", "n/cm2")
    # a threshold monitor read into two ledger cuts (review R2-S-17):
    # Al-27(n,alpha)Na-24, ENDF/B-VIII.0 group data of this chapter
    sig = np.array(nd["Al-27"]["mt107_b"]) * 1e-24
    ch = chi()
    rate = float(np.sum(sig * s["total"]))
    r.line("Monitor Al-27(n,alpha)Na-24 read into the ledger cuts")
    r.kv("rate per Al atom, core model", rate, ".4e", "1/s")
    rows = []
    for name, sp in (("core model", s["total"]), ("fission only", ch * s["phi_g1"] / ch.sum())):
        rt = float(np.sum(sig * sp))
        f01 = model.fraction_above(eg, sp, 1e5) * float(np.sum(sp))
        f1 = model.fraction_above(eg, sp, 1e6) * float(np.sum(sp))
        rows.append([name, rt / f01 * 1e27, rt / f1 * 1e27])
    r.table(["spectrum", "sig_eff >0.1 mb", "sig_eff >1 mb"], rows, ["", ".4f", ".4f"])
    r.kv("core: phi(>0.1) from fission factor / true", rows[0][1] / rows[1][1], ".3f")
    r.kv("core: phi(>1) from fission factor / true", rows[0][2] / rows[1][2], ".3f")
    r.kv("monitor reactions per Al atom in a CDR year", rate * t, ".3e")
    # which days does a monitor remember? constant rate over 365 calendar days;
    # share of the year-end activity made in the last 3 days
    r.line("share of year-end activity made in the last 3 d (constant rate, 365 d)")
    for prod, react in (("Na-24", "Al-27(n,a)"), ("Co-58", "Ni-58(n,p)"), ("Mn-54", "Fe-54(n,p)")):
        lam = math.log(2) / data.half_life(prod, "d")
        share = (1 - math.exp(-lam * 3)) / (1 - math.exp(-lam * 365))
        r.kv(f"  {react}{prod}, T1/2 {data.half_life(prod, 'd'):.4g} d", share, ".3f")
    return r


if __name__ == "__main__":
    concrete().save("companion/ch24/expected/l_concrete.txt")
    ledger().save("companion/ch24/expected/l_ledger.txt")
