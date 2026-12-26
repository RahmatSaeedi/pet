"""WE 8-6 (A): fast and thermal non-leakage of a bare core the size of the
HRR fuel region, from the slowing-down data of the HRR-like mixture.

Box 6 x 77 mm by 5 x 81 mm by 600 mm (hrr.pitch, grid, active height),
bare, with the extrapolation distance 2.13 D (Ch 7). tau: age theory of the
mixture (fission spectrum -> 0.625 eV) and the two-group value D1/Sigma_R1
(WE 8-3 constants). L^2 = D_th/Sigma_a,th with D_th from the Lamarsh H2O
diffusion coefficient scaled by the water fraction plus Al and U transport.
k = k_inf P_FNL P_TNL in the age-diffusion and two-group forms; critical
buckling and the critical radius of a bare cylinder 60 cm high.
"""
from __future__ import annotations

import math

from scipy.optimize import brentq

import finegroup as fgm
from common import (MASS_RATIO, MASS_NUMBER, age_table, data, lamarsh, mean_age, mixture, model, nxv,
                    thermal_constants, u238_resonances)
from homayoun.report import Report


def thermal_D_parts(mix):
    """The four Sigma_tr terms of thermal_D (for the hand line of WE 8-6)."""
    w = mix["fw"] / (3.0 * float(lamarsh("moderators_20C", "H2O")["D_cm"]))
    al = mix["Al-27"] * model.BARN * float(lamarsh("elements_2200", "Al")["sigma_s"]) \
        * (1 - model.mu0_lab(MASS_RATIO["Al-27"]))
    u = [mix[n] * model.BARN * nxv(n, "sigma_s_free") * (1 - model.mu0_lab(MASS_RATIO[n]))
         for n in ("U-235", "U-238")]
    return [("water f_w/(3 D_w)", w), ("Al", al), ("U-235", u[0]), ("U-238", u[1])]


def thermal_D(mix):
    fw = mix["fw"]
    s_tr_w = fw / (3.0 * float(lamarsh("moderators_20C", "H2O")["D_cm"]))
    s_tr = s_tr_w
    s_tr += mix["Al-27"] * model.BARN * float(lamarsh("elements_2200", "Al")["sigma_s"]) * (1 - model.mu0_lab(MASS_RATIO["Al-27"]))
    for n in ("U-235", "U-238"):
        s_tr += mix[n] * model.BARN * nxv(n, "sigma_s_free") * (1 - model.mu0_lab(MASS_RATIO[n]))
    return 1.0 / (3.0 * s_tr)


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    mix = mixture()
    comp = [("H-1", mix["H-1"]), ("O-16", mix["O-16"])]
    sp8 = 4 * math.pi * (u238_resonances()[2] / 10) ** 2     # barns
    s_al = mix["Al-27"] * model.BARN * nxv("Al-27", "sigma_s_free")
    extra = [(MASS_RATIO["Al-27"], s_al),
             (MASS_RATIO["U-238"], mix["U-238"] * model.BARN * sp8)]
    tau_at = mean_age(comp, Ec, table=age_table(comp, extra))
    fg = fgm.build(mix, T)
    c2 = fgm.collapse_all(fg, fgm.broad_map(fg["edges"], [2.0e7, 0.625]))
    D1 = 1.0 / (3.0 * c2["sig_tr"][0])
    tau_2g = D1 / (c2["sig_a"][0] + c2["S"][0, 1])
    th = thermal_constants(mix, T)
    Dth = thermal_D(mix)
    L2 = Dth / th["sig_a"]
    k_inf = fg["k_direct"]
    dd = data.nuclear()["diffusion_data"]
    d = float(dd["extrapolation_coefficient"]["value"]) * 3 * Dth
    a, b = [float(x) / 10 for x in str(data.reg("hrr.pitch")).split("x")]
    nx, ny = [int(x) for x in str(data.reg("hrr.grid")).split("x")]
    H = float(data.reg("hrr.active_height")) / 10
    B2 = model.buckling_box(nx * a + 2 * d, ny * b + 2 * d, H + 2 * d)
    out = []
    for name, tau in (("age theory", tau_at), ("two-group", tau_2g)):
        pf_age = model.fast_nonleakage_age(B2, tau)
        pf_grp = model.fast_nonleakage_group(B2, tau)
        pt = model.thermal_nonleakage(B2, L2)
        k_age = k_inf * pf_age * pt
        k_grp = k_inf * pf_grp * pt
        Bc2 = brentq(lambda x: k_inf * math.exp(-x * tau) / (1 + x * L2) - 1,
                     1e-6, 1.0)
        Bz2 = (math.pi / (H + 2 * d)) ** 2
        Rc = 2.405 / math.sqrt(Bc2 - Bz2) - d if Bc2 > Bz2 else float("nan")
        out.append((name, tau, pf_age, pf_grp, pt, k_age, k_grp, Bc2, Rc))
    return dict(k_inf=k_inf, L2=L2, Dth=Dth, d=d, B2=B2,
                dims=(nx * a, ny * b, H),
                rows=out, D1=D1, M2=L2 + tau_at)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.kv("core box (cm)", "%.1f x %.1f x %.1f" % s["dims"])
    for lab, v in thermal_D_parts(mixture()):
        r.kv(f"Sigma_tr thermal, {lab}", v, ".5f", "1/cm")
    r.kv("thermal D of the mixture", s["Dth"], ".4f", "cm")
    r.kv("extrapolation distance 2.13 D", s["d"], ".3f", "cm")
    r.kv("geometric buckling B^2", s["B2"], ".5f", "1/cm2")
    r.kv("thermal diffusion area L^2", s["L2"], ".3f", "cm2")
    r.kv("k-inf (ultra-fine, WE 8-3)", s["k_inf"], ".4f")
    r.kv("fast D1 = 1/(3 Sigma_tr,1)", s["D1"], ".3f", "cm")
    r.line()
    r.table(["tau from", "tau cm2", "PFNL exp", "PFNL 1/(1+)", "PTNL", "k exp", "k 2g"],
            [x[:7] for x in s["rows"]], ["s", ".2f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    r.line()
    r.table(["tau from", "B_c^2 (1/cm2)", "bare R_c, H=60 cm (cm)"],
            [[x[0], x[7], x[8]] for x in s["rows"]], ["s", ".5f", ".1f"])
    r.kv("ANL k_eff, reflected fresh LEU core", data.reg("hrr_anl.keff_leu_fresh"), ".5f")
    r.save("companion/ch08/expected/we6_nonleakage.txt")


if __name__ == "__main__":
    main()
