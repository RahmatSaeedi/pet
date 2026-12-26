"""Lesson sec-ch35-e-mird: the MIRD schema D = A~ S, the effective half-time
and a one-region (uniform whole body) S value. Output: expected/l_e_mird.txt"""
import common as c
from common import Report, m, data


# [start: solve]
def one_region(t_bio_h, mass_kg=75.0, phi_gamma=0.0):
    """Mean whole-body dose per Bq (Gy/Bq): A~ S with S = sum(Delta phi)/m.
    t_bio_h None means no biological removal."""
    p = c.f18()
    lam_p = m.LN2 / p["t_half_s"]
    lam_b = 0.0 if t_bio_h is None else m.LN2 / (t_bio_h * 3600.0)
    a_tilde = 1.0 / (lam_p + lam_b)                    # Bq s per Bq
    delta_beta = p["beta_frac"] * p["beta_mean_mev"]   # MeV per decay
    delta_gamma = p["photons_per_decay"] * p["e_ph_mev"]
    s = (delta_beta + phi_gamma * delta_gamma) * m.MEV_J / mass_kg
    return a_tilde, s, a_tilde * s
# [end: solve]


def main():
    p = c.f18()
    r = Report()
    a0, s0, d0 = one_region(None)
    r.kv("A~ per Bq, physical only (s)", a0, ".1f")
    r.kv("mean life 1/lambda (s)", p["t_half_s"] / m.LN2, ".1f")
    r.kv("S, positron only (Gy per Bq s)", s0, ".4e")
    r.kv("D, positron only (Gy per Bq)", d0, ".4e")
    _, s1, d1 = one_region(None, phi_gamma=1.0)
    r.kv("D, all photons absorbed (Gy per Bq)", d1, ".4e")
    r.kv("x 250 MBq: low, high (mGy)", d0 * 250e6 * 1e3, ".2f")
    r.line(f"                                  {d1 * 250e6 * 1e3:.2f}")
    r.line()
    r.line("effective half-time: 1/Te = 1/Tp + 1/Tb (F-18, Tp = 109.77 min)")
    rows = []
    for tb in (0.5, 1.0, 2.0, 6.0, 24.0, None):
        lam_p = m.LN2 / p["t_half_s"]
        lam_b = 0.0 if tb is None else m.LN2 / (tb * 3600.0)
        te_min = m.LN2 / (lam_p + lam_b) / 60.0
        a, s, d = one_region(tb)
        rows.append(["inf" if tb is None else f"{tb:.1f}", te_min, a / a0])
    r.table(["Tb (h)", "Te (min)", "A~/A~(phys)"], rows, ["", ".2f", ".3f"])
    r.line()
    r.kv("body of 50 kg instead of 75: dose factor", one_region(None, 50.0)[2] / d0, ".2f")
    r.line("two source organs, one target (invented): 100 x 2e-14 and 8000 x 5e-16 (Gy/Bq)")
    r.kv("near, far, sum", f"{100 * 2e-14:.1e}  {8000 * 5e-16:.1e}  {100 * 2e-14 + 8000 * 5e-16:.1e}", "")
    r.save("companion/ch35/expected/l_e_mird.txt")


if __name__ == "__main__":
    main()
