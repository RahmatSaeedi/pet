"""Lesson sec-ch18-b-gas: ion pairs, charge, field of a coaxial tube,
a teaching avalanche, and the induced charge of electrons and ions
(eq-ch18-pairs, eq-ch18-field, eq-ch18-gain, eq-ch18-induced).

    python companion/ch18/l_gas.py
"""
import math

import numpy as np

from common import E_C, Report, data, model, save, t18


def gain(a: float, v: float, b: float, alphas, fields, m: int = 4000):
    """ln M = integral of alpha_T(E(r)) dr from the radius r_c where E reaches
    the first table field down to the wire (trapezoid on a fine grid).
    Also returns the electron share of the induced charge, averaged over
    the places where the avalanche ions are born (weight alpha N dr)."""
    r_c = v / (fields[0] * math.log(b / a))          # E(r_c) = fields[0]
    r = np.linspace(a, r_c, m)
    e = v / (r * math.log(b / a))
    al = np.interp(e, fields, alphas)
    seg = 0.5 * (al[1:] + al[:-1]) * np.diff(r)
    ln_n = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])   # ln N(r)
    dn = al * np.exp(ln_n)                            # ions born per cm
    wgt = np.log(r / a) / math.log(b / a)             # electron share from r
    share = float(np.trapezoid(wgt * dn, r) / np.trapezoid(dn, r))
    return math.exp(ln_n[0]), r_c, share


def main() -> None:
    rep = Report()
    w = data.nuclear()["detector_gas"]["W_alpha_eV"]
    w_ar = float(w["Ar"]["value"])
    tw = t18("townsend_teaching")
    w_bf3 = float(tw["w_bf3_eV"])
    e_dep = 2312.3e3                                   # eV, B-10 alpha1 branch
    rep.line("Ion pairs and primary charge for the B-10 main branch (2.31 MeV)")
    rows = []
    for name, wv in (("argon (W measured)", w_ar), ("BF3 (W teaching)", w_bf3)):
        n0 = model.ion_pairs(e_dep, wv)
        rows.append([name, wv, n0, n0 * E_C * 1e15])
    rep.table(["gas", "W eV", "ion pairs", "charge fC"], rows, ["s", ".2f", ".4g", ".2f"])
    rep.line()
    g = t18("gas_tubes")
    a, b, v = g["anode_radius_cm"], g["diameter_cm"] / 2, g["voltage_V"]
    rep.line(f"Coaxial field, a = {a} cm, b = {b} cm, V = {v:.0f} V")
    rep.kv("ln(b/a)", math.log(b / a), ".4f")
    rows = []
    for r in (a, 2 * a, 10 * a, 0.1, 0.5, b):
        rows.append([r, model.coax_field(v, a, b, r)])
    rep.table(["r cm", "E V/cm"], rows, [".4f", ".4g"])
    rep.line()
    m, r_c, share = gain(a, v, b, tw["alpha_per_cm"], tw["field_V_per_cm"])
    rep.line("Teaching avalanche: alpha_T(E) from the register, integrated")
    rep.kv("radius where E = first table field", r_c, ".5f", "cm")
    rep.kv("same, in wire radii", r_c / a, ".2f")
    rep.kv("gas multiplication M_g", m, ".1f")
    rows = []
    for vv in (900.0, 1000.0, 1100.0, 1200.0, 1300.0):
        mm, _, _ = gain(a, vv, b, tw["alpha_per_cm"], tw["field_V_per_cm"])
        rows.append([vv, mm])
    rep.table(["V volt", "M_g"], rows, [".0f", ".1f"])
    rep.line()
    # induced charge (Shockley-Ramo, coaxial weighting potential)
    rep.line("Induced charge on the anode (Shockley-Ramo, coaxial)")
    rep.line("avalanche: shares averaged over where the ions are born")
    rep.kv("electrons (to the wire): share", share, ".4f")
    rep.kv("ions (to the cathode): share", 1 - share, ".4f")
    r_mid = b / 2
    fe2 = model.induced_fraction_coax(r_mid, a, a, b)
    fi2 = model.induced_fraction_coax(r_mid, b, a, b)
    rep.line("Ion-chamber mode, a pair made at r = b/2 (no avalanche)")
    rep.kv("electrons b/2 -> a: share", abs(fe2), ".4f")
    rep.kv("ions b/2 -> b: share", abs(fi2), ".4f")
    save(rep, "l_gas")


if __name__ == "__main__":
    main()
