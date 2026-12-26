"""Lesson sec-ch35-c-kerma: from photons to air kerma. Builds the F-18
air-kerma-rate constant step by step from the photon yield, the photon energy
and the NIST mass energy-absorption coefficient of air, then tabulates the
point-source dose rate. Output: expected/l_c_kerma.txt"""
import common as c
from common import Report, m, data


# [start: solve]
def steps():
    p = c.f18()
    mu = c.muen_air_511()                       # cm2/g, log-log at 511 keV
    fluence_1m = p["photons_per_decay"] / (4 * 3.141592653589793)
    # fluence per Bq s at 1 m, in 1/m2
    e_j = p["e_ph_mev"] * m.MEV_J
    k_per_bq = fluence_1m * e_j * mu * 0.1      # Gy/s per Bq at 1 m
    gamma = m.air_kerma_rate_constant(p["photons_per_decay"],
                                      p["e_ph_mev"], mu)
    return p, mu, fluence_1m, e_j, k_per_bq, gamma
# [end: solve]


def main():
    p, mu, fl, e_j, k, gamma = steps()
    r = Report()
    r.line("F-18 air-kerma-rate constant, built step by step")
    r.kv("photons per decay (2 x 0.9673)", p["photons_per_decay"], ".4f")
    r.kv("photon energy (MeV)", p["e_ph_mev"], ".5f")
    r.kv("photon energy (J)", e_j, ".4e")
    r.kv("mu_en/rho of air at 511 keV (cm2/g)", mu, ".5f")
    r.kv("mu_en/rho of air at 500 keV (cm2/g)", c.data.nuclear()["photon_energy_absorption"]["mu_en_rho_cm2_g"]["air"][0], ".5f")
    r.kv("mu_en/rho of air at 600 keV (cm2/g)", c.data.nuclear()["photon_energy_absorption"]["mu_en_rho_cm2_g"]["air"][1], ".5f")
    r.kv("photons /(Bq s m2) at 1 m", fl, ".4e")
    r.kv("kerma rate per Bq at 1 m (Gy/s)", k, ".4e")
    r.kv("Gamma (uGy m2 /(MBq h))", gamma, ".4f")
    r.line()
    r.line("point-source air kerma rate for 250 MBq (uGy/h), no body")
    rows = [[d, m.point_rate(gamma, 250.0, d)] for d in (0.3, 0.5, 1.0, 2.0, 3.0)]
    r.table(["r (m)", "rate (uGy/h)"], rows, [".1f", ".1f"])
    r.line()
    r.kv("ratio rate(0.5 m)/rate(1 m)", rows[1][1] / rows[2][1], ".3f")
    r.save("companion/ch35/expected/l_c_kerma.txt")


if __name__ == "__main__":
    main()
