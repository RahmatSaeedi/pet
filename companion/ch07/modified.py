"""Lesson h-modified: modified one-group theory (M^2 = L^2 + tau)
reproducing Lamarsh Examples 6.5 (bare U-235/graphite sphere) and 6.6
(bare U-235/water cylinder of least volume). Textbook check of the code."""
from __future__ import annotations

import math

from common import dd, element, fast_group, lamarsh_example, model, moderator
from homayoun.report import Report


# [start: solve]
def ex6_6():
    u, w = dd()["u235_thermal_lamarsh"], element("H")
    eta = dd()["eta_thermal_20C"]["U-235"]["value"]
    g = model.maxwell_factor()
    rho_f = lamarsh_example("ex6_6")["rho_U235"]
    ratio = rho_f * 18 / (1.0 * u["M"])            # N_F / N_H2O
    z = ratio * g * u["g_a_20C"] * u["sigma_a_b"] / (g * 2 * w["sigma_a"])
    f = z / (z + 1)
    kinf = eta * f
    l2 = (1 - f) * moderator("H2O")["L2_cm2"]
    m2 = l2 + fast_group("H2O")["tau_cm2"]
    b2 = model.material_buckling(kinf, m2)
    r, h = model.min_volume_cylinder(b2)
    r182 = math.sqrt(((model.J0_ZERO) ** 2 + (math.pi / 1.82) ** 2) / b2)
    mass = rho_f * math.pi * r * r * h / 1000      # kg
    m182 = rho_f * math.pi * r182 ** 2 * 1.82 * r182 / 1000
    return dict(z=z, f=f, kinf=kinf, l2=l2, m2=m2, b2=b2, r=r, h=h,
                hr=h / r, r182=r182, h182=1.82 * r182, mass=mass,
                m182=m182)


def ex6_5():
    eta = dd()["eta_thermal_20C"]["U-235"]["value"]
    l2m = moderator("graphite")["L2_cm2"]
    tau = fast_group("graphite")["tau_cm2"]
    b2 = model.buckling("sphere", lamarsh_example("ex6_5")["R_cm"])
    z = (1 + b2 * (l2m + tau)) / (eta - 1 - b2 * tau)
    f = z / (z + 1)
    return dict(b2=b2, z=z, f=f, kinf=eta * f, l2=(1 - f) * l2m)
# [end: solve]


def main():
    a, b = ex6_6(), ex6_5()
    t6, t5 = lamarsh_example("ex6_6"), lamarsh_example("ex6_5")
    r = Report()
    r.line("Example 6.6: U-235 + water, 0.0145 g/cm3     this code  Lamarsh")
    for key, lab, spec in [("kinf", "k_inf", ".4f"), ("m2", "M^2 cm2", ".1f"),
                           ("r182", "R (H = 1.82 R) cm", ".1f"),
                           ("h182", "H (H = 1.82 R) cm", ".1f"),
                           ("m182", "critical mass kg", ".2f")]:
        ref = {"kinf": t6["kinf"], "m2": t6["M2_cm2"], "r182": t6["R_cm"],
               "h182": t6["H_cm"], "m182": t6["mF_kg"]}[key]
        r.line(f"  {lab:<44}{a[key]:>9{spec}}{ref:>9{spec}}")
    b2t = model.material_buckling(t6["kinf"], t6["M2_cm2"])
    r_t = math.sqrt((model.J0_ZERO ** 2 + (math.pi / 1.82) ** 2) / b2t)
    r.kv("  R with Lamarsh's rounded k_inf", r_t, ".1f", "cm")
    r.kv("  B^2", a["b2"], ".4e", "1/cm2")
    r.kv("  exact least-volume H/R", a["hr"], ".4f")
    r.kv("  R, H at H/R exact", f"{a['r']:.1f} cm, {a['h']:.1f} cm")
    r.kv("  critical mass at H/R exact", a["mass"], ".3f", "kg")
    r.line()
    r.line("Example 6.5: U-235 + graphite sphere, R = 100 cm  code  Lamarsh")
    for key, lab, ref, spec in [("z", "Z", t5["Z"], ".2f"),
                                ("f", "f", t5["f"], ".3f"),
                                ("kinf", "k_inf", t5["kinf"], ".3f")]:
        r.line(f"  {lab:<44}{b[key]:>9{spec}}{ref:>9{spec}}")
    r.kv("  L_T^2 = (1-f) L_M^2", b["l2"], ".0f", "cm2")
    r.save("companion/ch07/expected/modified.txt")


if __name__ == "__main__":
    main()
