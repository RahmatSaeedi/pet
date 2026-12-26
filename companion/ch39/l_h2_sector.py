"""Lesson h2: annual-average concentration from a (fictional) wind rose.
Sector-averaged chi/Q, 16 sectors, five stability classes, Ar-41 from the
stack at the release rate of lesson e.  Also the cloud-gamma annual dose
with the semi-infinite and the finite-cloud factor."""
import math

import numpy as np

import chain as ch
import common as c
from common import Report, m

wr = c.reg("wind_rose.sectors")
g = c.reg("stack.geometry")
b = c.reg("stack.briggs")
F = m.buoyancy_flux(g["exit_velocity_m_s"], g["stack_diameter_m"],
                    g["exit_temperature_K"], g["ambient_temperature_K"])
lam = math.log(2.0) / c.ch32("ar41.half_life")["value"]
R = c.ch32("ar41.production_rate.open_beam_tube_D_6_cm.section_integrated")["value"]
hall = c.reg("ar41.hall")
Q = m.box_release_rate(R, lam, hall["vent_rate_per_h"] / 3600.0)
ar = c.ar41()
e_mev = ar["mean_photon_keV"] / 1000.0
rho = c.air_density_kg_m3()


def chi_bar(x, f_toward=1.0):
    """Annual sector-averaged chi (Bq/m3) per Bq/s, for a sector the wind
    blows toward with frequency f_toward, summed over classes."""
    tot = 0.0
    for cls, share in wr["class_share"].items():
        u10 = ch.met(cls)[0]
        p = c.reg("stability.wind_profile_exponent")[cls]
        u = m.power_law_wind(u10, g["stack_height_m"], p)
        H = g["stack_height_m"] + m.momentum_rise(g["exit_velocity_m_s"], g["stack_diameter_m"], u,
                                                  b["momentum_coeff"]) \
            + m.briggs_rise(F, u, x, b["buoyant_coeff"], b["xstar_coeff"], b["xfinal_over_xstar"])
        sz = float(ch.sigmas(cls, x)[1])
        tot += share * m.sector_chi_q(u, H, sz, x) * math.exp(-lam * x / u)
    return f_toward * tot


f = np.array(wr["freq"])
r = Report()
r.kv("wind-rose frequencies sum", f.sum(), ".4f")
r.kv("class shares sum", sum(wr["class_share"].values()), ".4f")
r.kv("Ar-41 release rate (lesson e)", Q, ".4e", "Bq/s")
r.line()
r.line("annual mean concentration and cloud-gamma kerma, busiest sector")
rows = []
fmax = float(f.max())
for x in c.reg("dose_model.receptors")["distances_m"]:
    cb = Q * chi_bar(x, fmax)
    K = 0.5 * cb * e_mev * m.MEV / rho * 8760 * 3600  # Gy per year
    rows.append([x, cb, K * 1e6])
r.table(["x m", "C annual Bq/m3", "uGy/a half space"], rows,
        ["g", ".3e", ".3e"])
uD = m.power_law_wind(ch.met("D")[0], 30.0, 0.15)
for x in (300.0, 500.0, 1000.0):
    sy, sz = (float(v_) for v_ in ch.sigmas("D", x))
    HD = ch.chi_q_at("D", x, "vented")[2]
    r.kv("%.0f m, class D: centreline / sector mean" % x, float(m.chi_q_ground(uD, HD, sy, sz)) / m.sector_chi_q(uD, HD, sz, x), ".3f")
r.line("busiest sector frequency %.2f; 22.5 degree sector; classes B-F" % fmax)
r.line()
r.line("sector profile at 500 m (annual Bq/m3), sector 1..16")
r.line("  " + " ".join(f"{Q * chi_bar(500.0, ff):.2e}" for ff in f[:8]))
r.line("  " + " ".join(f"{Q * chi_bar(500.0, ff):.2e}" for ff in f[8:]))
c.save(r, "l_h2_sector")
