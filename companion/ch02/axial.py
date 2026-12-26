"""Chapter 2 lesson (sec-ch02-d-axial): geometric acceptance along the axis
and the sensitivity of short and long axial-FOV scanners for a 70-cm line
source (a model of the NEMA sensitivity measurement).

Model: point sources on the axis, no attenuation, one ring diameter for all
scanners (that of the Biograph Vision, tag b) -- a teaching simplification.
"""
from __future__ import annotations

import numpy as np

import inputs
import model
from inputs import data
from homayoun.report import Report, write_csv

AFOVS = [26.1, 32.0, 106.0, 148.2, 194.0]         # cm, published AFOVs


# [start: solve]
def solve():
    d_ring = data.reg("pet_scanners.vision_ring_cm")
    src = data.reg("pet_physics.nema_phantom_mm")[0] / 10.0     # 70 cm
    rows = []
    for L in AFOVS:
        f0 = model.axial_acceptance(0.0, L, d_ring)
        fm = model.line_source_acceptance(src, L, d_ring)
        fc = model.line_source_mean_closed(src, L, d_ring)
        rows.append((L, f0, fm, fc))
    base = rows[0][2]
    b = inputs.beta_plus("F-18")
    vis = inputs.published("vision")
    q322 = inputs.published("quadra_mrd322")
    ue = inputs.published("uexplorer")
    eps_v = model.detection_efficiency(vis["s_cps_per_kBq"], b, rows[0][2])
    eps_q = model.detection_efficiency(q322["s_cps_per_kBq"], b, rows[2][2])
    return d_ring, src, rows, base, vis, q322, ue, eps_v, eps_q
# [end: solve]


def crystal_part():
    """Interaction probability of the Vision LSO crystal (20 mm) and the
    rest of eps (active-crystal share x energy window), A-032."""
    import photons
    _, _, mu = photons.crystal_mu(photons.LSO,
                                  data.reg("pet_materials.density_LSO"))
    t = data.reg("pet_scanners.vision_crystal_mm")[2] / 10.0
    return mu, t, model.interaction_probability(mu, t)


def main():
    d_ring, src, rows, base, vis, q322, ue, eps_v, eps_q = solve()
    r = Report()
    r.kv("ring diameter (all scanners)", d_ring, ".1f", "cm")
    r.kv("line source length", src, ".0f", "cm")
    r.line()
    r.table(["AFOV cm", "f(centre)", "mean numeric", "mean closed",
             "x 26.1 cm"],
            [[L, f0, fm, fc, fm / base] for L, f0, fm, fc in rows],
            [".1f", ".3f", ".4f", ".4f", ".2f"])
    r.line()
    r.line("Published NEMA sensitivities (cps/kBq) and their ratios:")
    r.kv("Vision (26.1 cm)", vis["s_cps_per_kBq"], ".1f")
    r.kv("Quadra MRD 322 (106 cm)", q322["s_cps_per_kBq"], ".0f")
    r.kv("uEXPLORER (194 cm)", ue["s_cps_per_kBq"], ".0f")
    r.kv("Quadra / Vision, measured", q322["s_cps_per_kBq"] / vis["s_cps_per_kBq"], ".2f")
    r.kv("uEXPLORER / Vision, measured", ue["s_cps_per_kBq"] / vis["s_cps_per_kBq"], ".2f")
    r.line()
    r.kv("eps backed out, Vision", eps_v, ".3f")
    r.kv("eps backed out, Quadra MRD 322", eps_q, ".3f")
    mu, t, p_int = crystal_part()
    r.kv("LSO mu at 511 keV", mu, ".4f", "1/cm")
    r.kv("interaction in 20 mm LSO", p_int, ".3f")
    r.kv("eps / interaction (rest of eps)", eps_v / p_int, ".3f")
    r.kv("point at centre, Vision: s", model.sensitivity_cps_per_kBq(
        inputs.beta_plus("F-18"), eps_v, rows[0][1]), ".1f", "cps/kBq")
    r.save("companion/ch02/expected/axial.txt")

    z = np.linspace(-100, 100, 401)
    cols = [model.axial_acceptance(z, L, d_ring) for L in (26.1, 106.0, 194.0)]
    write_csv("diagrams/data/ch02-axial.csv", ["z", "f26", "f106", "f194"],
              [[zz, a, b, c] for zz, a, b, c in zip(z, *cols)])


if __name__ == "__main__":
    main()
