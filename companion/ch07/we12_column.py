"""WE 7-12 (M): diffusion length from a (synthetic) exponential-column
measurement in HRR graphite. Axial flux phi(z) ~ sinh(g (H~ - z)) with
g^2 = 1/L^2 + 2 (pi/a~)^2; synthetic readings with 2 % noise (A-123) are
fitted by a pure exponential and by the sinh model; L follows after the
transverse-buckling correction. Shows which corrections matter."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import curve_fit

from common import ex, graphite_hrr, model
from homayoun.report import Report


# [start: solve]
def solve():
    p = ex("column_experiment")
    d, _, ell_true = graphite_hrr()
    dx = model.extrapolation_distance(d)
    a_t, h_t = p["side_cm"] + 2 * dx, p["height_cm"] + dx
    bt2 = 2 * (math.pi / a_t) ** 2                 # transverse buckling
    g_true = math.sqrt(1 / ell_true ** 2 + bt2)
    z = np.arange(p["z_first_cm"], p["z_last_cm"] + 0.1, p["dz_cm"])
    rng = np.random.default_rng(p["seed"])
    phi = np.sinh(g_true * (h_t - z)) * (1 + p["noise_rel"]
                                          * rng.standard_normal(z.size))
    sig = p["noise_rel"] * phi
    # (1) straight line through ln(phi): ignores the far-end reflection
    g_exp = -np.polyfit(z, np.log(phi), 1, w=phi / sig)[0]
    # (2) sinh model with the far (extrapolated) end at h_t
    f = lambda zz, c, g: c * np.sinh(g * (h_t - zz))
    (c, g), cov = curve_fit(f, z, phi, p0=(phi[0] / np.sinh(g_exp * h_t),
                                           g_exp), sigma=sig,
                            absolute_sigma=True)
    sg = math.sqrt(cov[1, 1])

    def ell(gg, bt):
        return 1 / math.sqrt(gg * gg - bt)
    l_sinh = ell(g, bt2)
    dl = abs(ell(g + sg, bt2) - ell(g - sg, bt2)) / 2
    return dict(ell_true=ell_true, g_true=g_true, g_exp=g_exp, g=g, sg=sg,
                l_exp=ell(g_exp, bt2), l_sinh=l_sinh, dl=dl,
                l_no_bt=1 / g,
                l_no_dx=ell(g, 2 * (math.pi / p["side_cm"]) ** 2),
                n=z.size, bt2=bt2, a_t=a_t, h_t=h_t, z=z,
                phi=phi / phi[0])
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.kv("true L (Table 5.2 scaled to 1.7)", s["ell_true"], ".2f", "cm")
    r.kv("extrapolated side a~", s["a_t"], ".2f", "cm")
    r.kv("transverse buckling 2(pi/a~)^2", s["bt2"], ".4e", "1/cm2")
    r.kv("1/L^2 (true)", 1 / s["ell_true"] ** 2, ".3e", "1/cm2")
    r.kv("true relaxation constant g", s["g_true"], ".5f", "1/cm")
    r.kv("extrapolated height H~", s["h_t"], ".2f", "cm")
    r.kv("readings", s["n"], "d")
    r.line()
    r.line("Synthetic readings, phi(z)/phi(30 cm), 2 % noise")
    zz, ff = list(s["z"]), list(s["phi"])
    r.table(["z cm"] + [f"{x:.0f}" for x in zz[:7]],
            [["phi"] + ff[:7]], ["s"] + [".4f"] * 7)
    r.table(["z cm"] + [f"{x:.0f}" for x in zz[7:]],
            [["phi"] + ff[7:]], ["s"] + [".4f"] * (len(zz) - 7))
    r.line()
    r.kv("g, pure exponential fit", s["g_exp"], ".5f", "1/cm")
    r.kv("g, sinh fit", f"{s['g']:.5f} +/- {s['sg']:.5f} 1/cm")
    r.line()
    r.kv("L, exponential fit + buckling", s["l_exp"], ".1f", "cm")
    r.kv("L, sinh fit + buckling", f"{s['l_sinh']:.1f} +/- {s['dl']:.1f} cm")
    r.kv("L if transverse leakage ignored", s["l_no_bt"], ".1f", "cm")
    r.kv("L if extrapolation ignored", s["l_no_dx"], ".1f", "cm")
    r.save("companion/ch07/expected/we12_column.txt")


if __name__ == "__main__":
    main()
