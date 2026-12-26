"""WE 39-1 (A): Ar-41 from the stack: concentration and cloud kerma at 500 m,
class D, centreline.  Production rate from Chapter 32 (integrated)."""
import math

import chain as ch
import cloud
import common as c
from common import Report, m

R = c.ch32("ar41.production_rate.open_beam_tube_D_6_cm.section_integrated")["value"]
lam = math.log(2.0) / c.ch32("ar41.half_life")["value"]
v = c.reg("ar41.hall")["vent_rate_per_h"] / 3600.0
Q = m.box_release_rate(R, lam, v)
x = 500.0
cq, u, H = ch.chi_q_at("D", x, "vented")
sy, sz = (float(a) for a in ch.sigmas("D", x))
tr = math.exp(-lam * x / u)
C = Q * cq * tr
ar = c.ar41()
e_mev = ar["mean_photon_keV"] / 1000.0
rho = c.air_density_kg_m3()
K_inf = m.cloud_kerma_semi_infinite(C, e_mev, rho)
Fl = cloud.at_energy(cloud.factors("D", x, "vented"), e_mev)
r = Report()
r.kv("Q release rate", Q, ".4e", "Bq/s")
r.kv("u at stack height", u, ".3f", "m/s")
r.kv("H effective (30 + rise)", H, ".2f", "m")
r.kv("sigma_y, sigma_z at 500 m", f"{sy:.2f}, {sz:.2f}", "", "m")
r.kv("exp(-H^2/2 sz^2)", math.exp(-0.5 * (H / sz) ** 2), ".5f")
r.kv("chi/Q ground centreline", cq, ".4e", "s/m3")
r.kv("decay in flight", tr, ".5f")
r.kv("C ground centreline", C, ".4e", "Bq/m3")
r.kv("kerma rate, semi-infinite", K_inf * 3600e9, ".4f", "nGy/h")
r.kv("whole plume / half space", Fl, ".4f")
r.kv("kerma rate, whole plume", K_inf * Fl * 3600e9, ".4f", "nGy/h")
r.kv("a year of it (8000 h, wind always this way)", K_inf * Fl * 3600 * 8000 * 1e6, ".3f", "uGy")
c.save(r, "we1_ar41")
