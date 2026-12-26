"""Lessons 6-8: point kernel, WE 33-1 (F-18 behind lead and concrete), line,
disk and volume sources, and the Chapter 23 kernel with its missing buildup."""
import math

import numpy as np

import common as C
from common import m

PHOT_PER_DECAY = 2.0 * 0.9673      # two 511 keV photons per positron (Ch 3: 0.9673)
E0 = 0.511


def kerma_rate_gyh(phi_rate_cm2_s: float) -> float:
    """Air kerma rate in Gy/h from a fluence rate of 511 keV photons."""
    k = float(m.air_kerma_response(E0))
    return phi_rate_cm2_s * k * m.GY_PER_MEV_CM2_G * 3600.0


def b_lastlayer(med, x):
    case = C.load_case(med, 0.5)          # 0.5 MeV MC stands in for 0.511 MeV
    return float(C.b_at(case, x))


# [start: solve]
def we1():
    s = C.reg("point_kernel")
    A = s["activity_GBq"] * 1e9
    r = s["distance_m"] * 100.0
    pb, co = m.make_medium("lead"), m.make_medium("concrete")
    t_pb, t_co = s["lead_cm"], s["concrete_cm"]
    mu_pb, mu_co = float(pb.mu(E0)), float(co.mu(E0))
    x_pb, x_co = mu_pb * t_pb, mu_co * t_co
    phi0 = A * PHOT_PER_DECAY / (4 * math.pi * r**2)
    unsh = kerma_rate_gyh(phi0)
    unc = unsh * math.exp(-(x_pb + x_co))
    b_pb = b_lastlayer("lead", x_pb + x_co)
    b_co = b_lastlayer("concrete", x_pb + x_co)
    b_last = b_lastlayer("concrete", x_co)
    return {"B_concrete_own": b_last, "dose_last_uGyh": unc * 1e6 * b_last, "phi0": phi0, "unshielded_mGyh": unsh * 1e3, "x_pb": x_pb, "x_co": x_co,
            "uncollided_uGyh": unc * 1e6, "B_lead_at_total": b_pb, "B_concrete_at_total": b_co,
            "dose_lo_uGyh": unc * 1e6 * min(b_pb, b_co), "dose_hi_uGyh": unc * 1e6 * max(b_pb, b_co)}
# [end: solve]


def line_source():
    s = C.reg("line_source")
    L = s["length_m"] * 100.0
    S_l = s["activity_per_m_GBq"] * 1e9 / 100.0 * PHOT_PER_DECAY
    rows = []
    for a_m in s["perp_distance_m"]:
        a = a_m * 100.0
        phi = S_l * m.sievert_line(a, -L / 2, L / 2, 0.0)
        approx_pt = S_l * L / (4 * math.pi * a**2)
        rows.append((a_m, kerma_rate_gyh(phi) * 1e6, kerma_rate_gyh(approx_pt) * 1e6,
                     phi / approx_pt))
    return rows


def disk_volume():
    rows = []
    for h in (10.0, 30.0, 100.0):
        rows.append((h, m.disk_on_axis(h, 20.0, 0.0),
                     m.disk_on_axis(h, 20.0, 2.0), 0.25 * math.log(1 + (20.0 / h) ** 2)))
    sph = []
    mu = float(m.make_medium("water").mu(E0))
    for d in (30.0, 60.0, 120.0):
        sph.append((d, m.sphere_volume_source(d, 10.0, mu),
                    (4 / 3) * math.pi * 10.0**3 / (4 * math.pi * d**2)))
    return rows, sph


def line_with_buildup():
    """The pipe behind lead WITH the buildup factor: (distance, uncollided uGy/h,
    B(X/cos) under the integral, B at the perpendicular depth taken outside)."""
    from scipy.integrate import quad
    s, case = C.reg("line_source"), C.load_case("lead", 0.5)
    b = float(m.make_medium("lead").mu(E0)) * s["lead_cm"]
    half = s["length_m"] * 50.0
    S_l = s["activity_per_m_GBq"] * 1e9 / 100.0 * PHOT_PER_DECAY
    rows = []
    for a_m in s["perp_distance_m"]:
        a = a_m * 100.0
        th = math.atan2(half, a)
        unc = quad(lambda p: math.exp(-b / math.cos(p)), -th, th)[0]
        tot = quad(lambda p: math.exp(-b / math.cos(p)) * float(C.b_at(case, b / math.cos(p))), -th, th)[0]
        u = kerma_rate_gyh(S_l * unc / (4 * math.pi * a)) * 1e6
        rows.append((a_m, u, u * tot / unc, u * float(C.b_at(case, b))))
    return b, rows


def ch23_kernel():
    s = C.reg("ch23_kernel")
    w = m.make_medium("water")
    E = s["energy_MeV"]
    mu = float(w.mu(E))
    mu_a = float(m.mu_en_rho("water", E)) * w.rho
    c1, c2 = C.load_case("water", 1.0), C.load_case("water", 2.0)
    wt = math.log(E / 1.0) / math.log(2.0)            # interpolation in ln E
    rows = []
    for r in s["radii_cm"]:
        x = mu * r
        B = math.exp((1 - wt) * math.log(float(C.b_at(c1, x))) + wt * math.log(float(C.b_at(c2, x))))
        k23 = mu_a * math.exp(-mu_a * r) / (4 * math.pi * r**2)
        k_nb = mu_a * math.exp(-mu * r) / (4 * math.pi * r**2)
        k_b = k_nb * B
        rows.append((r, x, k23 / k_nb, k_b / k_nb))
    return mu, mu_a, rows


def main():
    r = C.Report()
    w = we1()
    r.line("WE 33-1: F-18 10 GBq, 1 m, lead 2 cm + concrete 20 cm (511 keV)")
    r.table(["quantity", "value"],
            [["photon fluence rate cm-2 s-1", f"{w['phi0']:.4g}"],
             ["unshielded kerma mGy/h", f"{w['unshielded_mGyh']:.4f}"],
             ["mu t lead", f"{w['x_pb']:.3f}"], ["mu t concrete", f"{w['x_co']:.3f}"],
             ["uncollided uGy/h", f"{w['uncollided_uGyh']:.4g}"],
             ["B lead at total mfp", f"{w['B_lead_at_total']:.3f}"],
             ["B concrete at total mfp", f"{w['B_concrete_at_total']:.3f}"],
             ["B concrete at own mfp", f"{w['B_concrete_own']:.3f}"],
             ["dose last-layer uGy/h", f"{w['dose_last_uGyh']:.4g}"],
             ["dose low uGy/h", f"{w['dose_lo_uGyh']:.4g}"],
             ["dose high uGy/h", f"{w['dose_hi_uGyh']:.4g}"]], ["s", "s"])
    r.line()
    r.line("WE 33-2: 2 m line, 1 GBq/m, unshielded: exact vs point approx.")
    r.table(["a m", "exact uGy/h", "point uGy/h", "ratio"],
            [list(x) for x in line_source()], [".1f", ".4g", ".4g", ".4f"])
    r.line()
    dk, sp = disk_volume()
    r.line("Disk R=20 cm on axis: exact, with shield b=2, log formula (b=0)")
    r.table(["h cm", "b=0", "b=2", "log form"], [list(x) for x in dk], [".0f", ".5f", ".5f", ".5f"])
    r.line("Sphere R=10 cm water 511 keV, no shield: volume source vs point")
    r.table(["d cm", "exact", "point (self-abs. ignored)", "exact/point"],
            [[d, a, b, a / b] for d, a, b in sp], [".0f", ".5g", ".5g", ".4f"])
    y = float(m.make_medium("water").mu(E0)) * 10.0
    r.line(f"far away, closed form: y = mu R = {y:.4f}, f = {m.sphere_far_fraction(y):.4f}")
    r.line("  f at y = 0.1, 1, 3, 10: " + ", ".join(f"{m.sphere_far_fraction(q):.4f}" for q in (0.1, 1.0, 3.0, 10.0)))
    kair = float(m.air_kerma_response(0.511))
    r.line(f"k_air(0.511 MeV) = E mu_en/rho (air) = {kair:.6f} MeV cm2/g")
    r.line()
    mu, mu_a, rows = ch23_kernel()
    r.line(f"Ch 23 kernel, water 1.25 MeV: mu {mu:.5f}, mu_a {mu_a:.5f} per cm")
    r.table(["r cm", "mu r", "K23/K_mu", "K_buildup/K_mu"], [list(x) for x in rows],
            [".0f", ".3f", ".3f", ".3f"])
    r.save("companion/ch33/expected/l_kernel.txt")


if __name__ == "__main__":
    main()
