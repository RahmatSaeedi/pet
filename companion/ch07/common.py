"""Chapter 7 shared inputs: every data key in one place."""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
import model  # noqa: E402  (companion/ch07/model.py)
import sn  # noqa: E402

MODERATORS = ["H2O", "D2O", "Be", "graphite"]
NAME_FA = {"H2O": "آب سبک", "D2O": "آب سنگین", "Be": "بریلیم", "graphite": "گرافیت"}


def dd():
    return data.nuclear()["diffusion_data"]


def moderator(name: str) -> dict:
    """Lamarsh Table 5.2 row: density, D_cm, sigma_a_cm, L2_cm2, L_cm.

    One value per quantity (Chapter 7 review 2, coordinator): L_cm is
    returned as sqrt(D_cm / sigma_a_cm), consistent with the same row's D
    and Sigma_a; the textbook's printed (rounded) L is kept as L_printed
    (Be prints 21 cm although sqrt(480) = 21.9). L2_cm2 stays as printed."""
    row = dict(dd()["moderators_20C"][name])
    row["L_printed"] = row["L_cm"]
    row["L_cm"] = (row["D_cm"] / row["sigma_a_cm"]) ** 0.5
    return row


def fast_group(name: str) -> dict:
    return dd()["fast_group"][name]


def element(name: str) -> dict:
    return dd()["elements_2200"][name]


def lamarsh_example(key: str) -> dict:
    return dd()["lamarsh_examples"][key]


def la13511(key: str) -> dict:
    return dd()["la13511"][key]


def ex(key: str) -> dict:
    """Chapter 7 register entry (group diffusion07) value."""
    return data.reg(f"diffusion07.{key}")


def graphite_hrr():
    """Graphite of the HRR reflector (1.7 g/cm3): Lamarsh Table 5.2 values
    scaled by density (D ~ 1/rho, Sigma_a ~ rho). Returns (D, Sa, L)."""
    g = moderator("graphite")
    rho = data.reg("hrr.graphite_density")
    return model.scale_density(g["D_cm"], g["sigma_a_cm"], g["density"], rho)


def derived_from_table_ii3(name: str, mass_number: float):
    """Thermal D, Sigma_a (Maxwellian-averaged 1/v) and L from Lamarsh Table
    II.3 cross sections with the free-nucleus mu_bar = 2/(3A)."""
    e = element(name)
    s_tr = model.sigma_tr(e["N"], e["sigma_s"], e["sigma_a"], mass_number)
    d = model.diffusion_coefficient(s_tr)
    s_a = e["N"] * e["sigma_a"] * model.maxwell_factor()
    return d, s_a, math.sqrt(d / s_a), s_tr


def one_speed_transport(name: str):
    """Isotropic-scattering one-speed equivalent of a Table 5.2 moderator for
    S_N comparisons: Sigma_t = Sigma_tr = 1/(3D), Sigma_s = Sigma_t - Sigma_a
    (transport-corrected isotropic scattering)."""
    m = moderator(name)
    st = 1.0 / (3.0 * m["D_cm"])
    return {"st": st, "ss": st - m["sigma_a_cm"]}


def lamarsh_u_graphite(rho_f: float, rho_m: float = 1.6):
    """Thermal one-group constants of a homogeneous U-235/graphite mixture
    (Lamarsh Example 6.8 method): Z, f, k_inf, L2 = (1-f) L2_M, and the
    material constants (D, Sa, nuSf) with D = D_M (dilute fuel)."""
    u = dd()["u235_thermal_lamarsh"]
    c = element("C")
    g = moderator("graphite")
    eta = dd()["eta_thermal_20C"]["U-235"]["value"]
    z = rho_f * round(c["M"]) * u["g_a_20C"] * u["sigma_a_b"] / (rho_m * u["M"] * c["sigma_a"])
    f = z / (z + 1.0)
    kinf = eta * f
    l2 = (1.0 - f) * g["L2_cm2"]
    d = g["D_cm"]
    s_a = d / l2
    return {"Z": z, "f": f, "kinf": kinf, "L2": l2, "D": d, "sa": s_a,
            "nusf": kinf * s_a}
