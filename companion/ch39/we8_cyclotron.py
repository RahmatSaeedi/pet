"""WE 39-8 (A): one year of the cyclotron building (the design basis): C-11,
F-18, N-13 and Ar-41 at 300 m.  One class (D), one sector, one height."""
import math

import numpy as np

import chain as ch
import cloud
import common as c
from common import Report, m

pub = c.reg("cyclotron_release.published")
t = c.reg("cyclotron_release.teaching")
hrs = t["beam_hours_per_a"]
lamA = math.log(2) / c.ch32("ar41.half_life")["value"]
P = c.ch32("ar41.production_rate.vault_air")["value"]
A_ar = P * lamA * hrs * 3600.0
x = 300.0
cq, u, H = ch.chi_q_at("D", x, "vented")
f = cloud.factors("D", x, "vented")
fs = t["sector_frequency"]
rho = c.air_density_kg_m3()
T12 = {"C-11": 1221.8, "N-13": 597.9, "F-18": 6586.2, "Ar-41": 6576.6}
nuc = c.data.nuclear()["photon32"]["nuclides"]
Q = {"C-11": pub["C-11"], "N-13": t["N-13"], "F-18": pub["F-18"], "Ar-41": A_ar}
b = 1.2 / 3600
r = Report()
r.kv("Ar-41 atoms made per second (vault air, Chapter 32)", P, ".4g", "1/s")
r.kv("Ar-41 released per year if every atom leaves at once", A_ar, ".3e", "Bq")
r.kv("chi/Q, D, 300 m; u; H", f"{cq:.3e}; {u:.2f}; {H:.1f}")
rows, tot = [], 0.0
for n, q in Q.items():
    lam = math.log(2) / nuc[n]["half_life_s"]
    e = nuc[n]["mean_photon_keV"] / 1000.0
    tr = math.exp(-lam * x / u)
    TC = q * cq * fs * tr
    G = cloud.at_energy(f, 0.511 if n != "Ar-41" else e)
    K = m.cloud_kerma_semi_infinite(TC, e, rho)
    tot += K * G
    rows.append([n, q, tr, TC, e, K, G, K * G])
r.table(["nuclide", "Bq/a", "left", "Bq s/m3", "MeV", "half space Gy", "factor", "Gy/a"], rows,
        ["s", ".3e", ".3f", ".3e", ".3f", ".3e", ".3f", ".3e"])
r.kv("sum, cloud", tot, ".3e", "Gy/a")
o = c.reg("inhalation_public.other")
i18 = rows[2][3] * b
r.kv("F-18 inhaled", i18, ".3g", "Bq/a")
r.kv("F-18 inhalation dose, low and high coefficient", f"{i18 * float(o['F-18_low']):.2e}, {i18 * float(o['F-18_high']):.2e}", "", "Sv/a")
i11 = rows[0][3] * b
r.kv("C-11 inhaled; dose as carbon dioxide", f"{i11:.3g} Bq; {i11 * float(o['C-11_dioxide']):.2e} Sv")
r.kv("cloud sum / natural background 2.4 mSv", tot / 2.4e-3, ".2e")
r.line()
r.line("sector mean of the cloud kerma against the axis, 300 m, 0.5 MeV")


def at_angle(deg, n=1):
    """Kerma at 300 m when the wind blows deg degrees beside the receptor."""
    x0, y0 = 300.0 * math.cos(math.radians(deg)), 300.0 * math.sin(math.radians(deg))
    _, u_, H_ = ch.chi_q_at("D", 300.0, "vented")
    conc, _, _ = cloud.path_conc("D", x0, "vented", H=H_, u=u_)
    f = lambda dx, y, z: 0.5 * (conc(dx, y - y0, z) + conc(dx, y + y0, z))
    return cloud.plume_kernel(f, 0.5, n)


ax = at_angle(0.0)
tht = np.arange(0.0, 180.1, 2.8125)
ks = np.array([at_angle(a) for a in tht]) / ax
half = math.pi * 300.0 / 16
r.kv("half width of the sector", half, ".1f", "m")
r.kv("11.25 degrees beside the axis / axis", ks[4], ".3f")
r.kv("  finer grid", at_angle(11.25, 2) / at_angle(0.0, 2), ".3f")
mean = lambda a, b: float(np.trapezoid(ks[a:b + 1], tht[a:b + 1]) / (tht[b] - tht[a]))
own, nb = mean(0, 4), mean(4, 12)
r.kv("mean over the own sector", own, ".3f")
r.kv("mean over one neighbour", nb, ".3f")
r.kv("own + two neighbours, equal wind share", own + 2 * nb, ".3f")
r.kv("all sixteen sectors, equal wind share", mean(0, 64) * 16, ".3f")
sy = float(ch.sigmas("D", 300.0)[0])
r.kv("ground concentration: sector mean / axis", sy * math.sqrt(2 * math.pi) / (2 * half), ".3f")
c.save(r, "we8_cyclotron")
