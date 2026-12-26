"""WE 13-9 (N): spatial xenon oscillation, why a small core is stable.

(1) Equilibrium xenon of the HRR in the one-group sense: rho_X =
    (y_I + y_X)/nu * phi/(phi + phi_X), phi_X = lambda_X/sigma_X,
    with the Westcott g sigma_0 of Xe-135 and the in-core phi_th of A-100.
(2) Eigenvalue separation d of the first spatial harmonic (modified one-group
    bare cylinder) for the HRR (benchmark size with 8 cm savings) and for a
    large illustrative core (A-246); radii scanned at the large core's H/R.
(3) Two-mode linear model of iodine and xenon (model.xenon_tilt_matrix):
    largest real part and period of the tilt mode, without power feedback
    and with the HRR power defect per unit relative power.
"""
from __future__ import annotations

import math

import numpy as np

from common import data, model, thermal, feedback
from homayoun.report import Report, write_csv


def xenon_inputs():
    """sigma_X (cm2), lambda_I, lambda_X (1/s), yields y_I, y_X, nu-bar."""
    nuc = data.nuclear()
    xs = nuc["neutron_xs"]["nuclides"]["Xe-135"]
    y = nuc["neutron_xs"]["fission"]["U-235"]["yields_thermal"]
    sig = xs["sigma_g"]["value"] * xs["g_g"]["value"] * 1e-24       # cm2
    lamI = math.log(2) / data.half_life("I-135", "s")
    lamX = math.log(2) / data.half_life("Xe-135", "s")
    yI = y["I-135_cumulative"]["value"]
    yX = y["Xe-135_independent"]["value"] + y["Xe-135m_independent"]["value"]
    nu = nuc["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]["value"]
    return sig, lamI, lamX, yI, yX, nu


def hrr_core():
    """Equivalent bare size of the HRR (8 cm savings) and EIR M^2, k_inf."""
    s = float(data.reg("hrr.axial_reflector_savings_cm"))
    R = float(data.reg("hrr.fuel_trap_radius_cm")) + s
    H = float(data.reg("hrr.active_height")) / 10 + 2 * s
    row = data.reg("hrr_xs2g.fuel_leu_bu0")
    M2 = row[0] / (row[2] + row[6]) + row[1] / row[3]
    return R, H, M2, float(row[7])


# [start: solve]
def solve():
    xe = xenon_inputs()                       # sig, lamI, lamX, yI, yX, nu
    sig, lamI, lamX, yI, yX, nu = xe
    phi = float(data.reg("spectra06.phi_th")[1])                  # in-core
    eq = model.xenon_equilibrium(phi, *xe)
    R, H, M2, kinf = hrr_core()
    hrr = model.bare_separation(R, H, M2, kinf)
    aP = model.power_defect(10.0e6, thermal(), feedback())        # per unit n
    big = data.reg("ch13.xenon_cases")
    pb, scan = big["large_core_phi"], []
    for r in big["radii_cm"]:
        h = r * big["large_core_H_cm"] / big["large_core_R_cm"]
        d = model.bare_separation(r, h, big["large_core_M2_cm2"],
                                  big["large_core_kinf"])["d_min"]
        scan.append((r, h, d, model.xenon_tilt_growth(pb, *xe, d),
                     model.xenon_tilt_growth(pb, *xe, d, alphaP=aP)))
    g_hrr = model.xenon_tilt_growth(phi, *xe, hrr["d_min"])
    d_crit = {}
    for name, f in (("HRR", phi), ("large", pb)):
        sp = sig * f                                    # sigma_X phi, 1/s
        R0 = (yI + yX) / nu * sp / (lamX + sp)          # |rho_X|, equilibrium
        d_crit[name] = (sp * R0 - yX * sp / nu) / (lamI + lamX + sp)
    return dict(xe=xe, phi=phi, eq=eq, R=R, H=H, M2=M2, kinf=kinf, hrr=hrr,
                aP=aP, scan=scan, g_hrr=g_hrr, big=big, d_crit=d_crit)
# [end: solve]


def main():
    s = solve()
    sig, lamI, lamX, yI, yX, nu = s["xe"]
    rep = Report()
    rep.line("Equilibrium xenon in the HRR (one-group sense)")
    rep.kv("sigma_X = g sigma_0", sig * 1e24, ".4g", "b")
    rep.kv("lambda_I, lambda_X", f"{lamI:.4e}, {lamX:.4e}", "", "1/s")
    rep.kv("y_I, y_X (incl. 135mXe)", f"{yI:.5f}, {yX:.5f}")
    rep.kv("in-core phi_th (teaching)", s["phi"], ".3e", "n/(cm2 s)")
    rep.kv("phi_X = lambda_X/sigma_X", s["eq"]["phiX"], ".4e", "n/(cm2 s)")
    rep.kv("phi/phi_X", s["phi"] / s["eq"]["phiX"], ".3f")
    rep.kv("rho_X equilibrium", s["eq"]["rho"] * 1e5, ".0f", "pcm")
    rep.kv("rho_X saturation (y/nu)", s["eq"]["rho_max"] * 1e5, ".0f", "pcm")
    rep.line()
    rep.line("Separation of the first harmonic (modified one-group)")
    rep.kv("HRR R, H with 8 cm savings", f"{s['R']:.2f}, {s['H']:.1f}", "", "cm")
    rep.kv("M^2 (EIR fresh LEU), k_inf", f"{s['M2']:.2f}, {s['kinf']:.4f}")
    rep.kv("B0^2", s["hrr"]["B0"], ".5e", "1/cm2")
    rep.kv("d azimuthal, d axial", f"{s['hrr']['d_az']:.4f}, "
           f"{s['hrr']['d_ax']:.4f}")
    rep.kv("d / rho_X (HRR)", s["hrr"]["d_min"] / s["eq"]["rho"], ".2f")
    rep.kv("tilt mode of the HRR: growth", s["g_hrr"][0], ".3e", "1/s")
    rep.kv("d_crit (no power feedback), HRR phi", s["d_crit"]["HRR"], ".5f")
    rep.kv("d_crit, large-core phi", s["d_crit"]["large"], ".5f")
    rep.line()
    b = s["big"]
    rep.line(f"Scan at H/R = {b['large_core_H_cm'] / b['large_core_R_cm']:.3f},"
             f" M2 {b['large_core_M2_cm2']:g}, k_inf {b['large_core_kinf']:g},"
             f" phi {b['large_core_phi']:.1e}")
    rep.kv("HRR power defect per unit n", s["aP"] * 1e5, ".1f", "pcm")
    rep.table(["R cm", "H cm", "d", "growth 1/h", "period h",
               "with aP 1/h"],
              [[r, h, d, g0[0] * 3600, g0[1] / 3600, g1[0] * 3600]
               for r, h, d, g0, g1 in s["scan"]],
              [".0f", ".0f", ".5f", "+.4f", ".1f", "+.4f"])
    rep.save("companion/ch13/expected/we9_xenon.txt")
    write_csv("diagrams/data/ch13-xenon.csv", ["R", "g0", "g1"],
              [[r, g0[0] * 3600, g1[0] * 3600] for r, h, d, g0, g1 in s["scan"]])


if __name__ == "__main__":
    main()
