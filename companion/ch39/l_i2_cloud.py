"""Lesson i2: the gamma dose from the cloud: half space, layer, whole plume."""
import math

import chain as ch
import cloud
import common as c
from common import Report, data, m

rho = c.air_density_kg_m3()
nist = data.nuclear()["shield_attenuation"]
E_t, mu_t = nist["energies_MeV"]["air"], nist["mu_rho"]["air"]
r = Report()
r.line("Klein-Nishina mu/rho of air (all electrons) against NIST total")
rows = []
for E in (0.3, 0.5, 0.8, 1.0):
    kn = c.mu_air(E) / rho * 10
    rows.append([E, kn, mu_t[E_t.index(E)], kn / mu_t[E_t.index(E)] - 1.0])
r.table(["E MeV", "KN cm2/g", "NIST cm2/g", "KN/NIST-1"], rows, ["g", ".5f", ".5f", ".4f"])
ar = c.ar41()
e = ar["mean_photon_keV"] / 1000.0
r.kv("Ar-41 photon energy per decay", e, ".4f", "MeV")
r.kv("mean free path at 1.29 MeV", 1 / c.mu_air(1.2936), ".1f", "m")
r.kv("air density", rho, ".4f", "kg/m3")
hs = m.cloud_kerma_semi_infinite(1.0, e, rho)
r.kv("half space, Ar-41, per Bq/m3", hs, ".4e", "Gy/s")
r.kv("  same", hs * 3600e9, ".4f", "nGy/h")
sub = c.reg("inhalation_public.submersion_Sv_d_per_Bq_m3")
net = ch.network()
r.line()
r.line("half-space kerma against published submersion coefficient (effective dose)")
rows = [["Ar-41", hs * 86400, sub["Ar-41"], sub["Ar-41"] / (hs * 86400)]]
for nm in ("Kr-85m", "Kr-87", "Kr-88", "Xe-133", "Xe-135"):
    k = m.cloud_kerma_semi_infinite(1.0, float(net.e_em[net.index(nm)]), rho) * 86400
    rows.append([nm, k, sub[nm], sub[nm] / k])
r.table(["nuclide", "kerma Gy/d", "Sv/d", "ratio"], rows, ["s", ".3e", ".3e", ".3f"])
r.line()
r.line("Ar-41 whole plume / half space of the ground concentration, stack, class D")
rows = []
for x in (100.0, 200.0, 300.0, 500.0, 1000.0, 2000.0, 5000.0):
    f = cloud.at_energy(cloud.factors("D", x, "vented"), e)
    cq = ch.chi_q_at("D", x, "vented")[0]
    rows.append([x, cq, f, cq * f * hs * 38561 * 3600e9])
r.table(["x m", "chi/Q", "factor", "nGy/h at 38561 Bq/s"], rows, ["g", ".3e", ".3g", ".3g"])
E = 1.0
a = cloud.kerma_per_release("D", 500.0, "vented", E, uncollided=True)
b = cloud.kerma_per_release("D", 500.0, "vented", E)
r.kv("share of photons without a collision, 1 MeV, 500 m", a / b, ".3f")
r.line()
r.line("By hand: a line at height H, Q/u per metre, no attenuation: E mu_en/(4 H)")
Q = 38561.0
_, u, H = ch.chi_q_at("D", 300.0, "vented")
men = c.mu_en_rho_air(e)
r.kv("Q/u; mu_en/rho", f"{Q / u:.0f} Bq/m; {men:.5f} m2/kg")
line = Q / u * e * m.MEV * men / (4 * H)
r.kv("line source", line * 3600e9, ".4f", "nGy/h")
r.line()
r.line("RC1 stack, 300 m, D: cloud kerma against the share of noble gas")
r.line("that leaves the water (chain: 1)")
Qr = ch.released_activity("RC1", "vented")
d = ch.dose_per_nuclide(Qr, "D", 300.0, "vented")
ng = sum(d["cg_fin"][i] for i, n in enumerate(net.names) if c.group_of(n) == "noble")
rest = d["cg_fin"].sum() - ng
eff = ch.effective_inhalation(d)
pn = c.reg("source_term.pool_noble")
r.table(["share", "cloud uGy", "iodine uSv", "ratio"],
        [[f, (ng * f + rest) * 1e6, eff * 1e6, (ng * f + rest) / eff]
         for f in (1.0, pn["expelled"], pn["assumed"], pn["tests"][1], 0.01, pn["tests"][0])],
        ["g", ".3f", ".3f", ".3g"])
r.kv("share at which both are equal", (eff - rest) / ng, ".3f")
r.line()
r.line("Rb-88 from Kr-88 decaying in the hall (leak path), airborne, no loss")
i, j = net.index("Kr-88"), net.index("Rb-88")
Ql = ch.released_activity("RC1", "isolated")
v = c.reg("source_term.confinement")["isolated_leak_per_h"] / 3600.0
dl = ch.dose_per_nuclide(Ql, "D", 300.0, "isolated")
qrb = net.lam[j] / (net.lam[j] + v) * Ql[i]          # Bq released, from the hall balance
geo = cloud.factors("D", 300.0, "isolated")
krb = 0.5 * qrb * dl["chi_q"] * math.exp(-net.lam[j] * 300.0 / dl["u"]) * float(net.e_em[j]) * m.MEV / rho \
    * cloud.at_energy(geo, float(net.e_em[j]))
r.kv("released Rb-88 / Kr-88", qrb / Ql[i], ".3f")
r.kv("Rb-88 photons per decay", float(net.e_em[j]), ".3f", "MeV")
r.kv("added to the cloud kerma of the leak path", krb / dl["cg_fin"].sum(), ".3f")
r.kv("Kr-88 share, leak path", dl["cg_fin"][i] / dl["cg_fin"].sum(), ".3f")
r.line()
r.line("Second kernel: B = 1 + (mu/mu_en - 1) mu r (keeps energy), Ar-41 and")
r.line("low energies: whole plume / half space at 300 m, stack, class D")


def kernel2(E, x0, path="vented"):
    mu, me = c.mu_air(E), c.mu_en_rho_air(E)
    a = mu / (me * rho) - 1.0
    keep = cloud.B
    cloud.B = lambda _E, y: 1.0 + a * y
    try:
        conc, _, _ = cloud.path_conc("D", x0, path)
        k = cloud.plume_kernel(conc, E)
    finally:
        cloud.B = keep
    return k / (ch.chi_q_at("D", x0, path)[0] * cloud.half_space(E))


r.table(["E MeV", "300 m", "1000 m"], [[E, kernel2(E, 300.0), kernel2(E, 1000.0)] for E in (0.08, 0.25, 0.5, e, 2.0)],
        ["g", ".3f", ".3f"])
f05 = kernel2(0.5, 300.0)
lo = {E: kernel2(E, 300.0) / f05 for E in (0.08, 0.25)}
cg, iX, iY = d["cg_fin"], net.index("Xe-133"), net.index("Xe-135")
miss = (cg[iX] * (lo[0.08] - 1) + cg[iY] * (lo[0.25] - 1)) / cg.sum()
r.kv("cloud kerma missed by the flat factor under 0.5 MeV", miss, ".3f")
r.line()
s14 = 0.79                                 # Chapter 14, sec-ch14-d-xenon
lx, li = net.lam[iY], net.lam[net.index("I-135")]
A0 = net.lam * ch.n_shutdown()
hx = math.exp(-lx * 3600.0)
grow = lx / (li - lx) * (math.exp(-lx * 3600.0) - math.exp(-li * 3600.0)) * A0[net.index("I-135")]
x_ours = ch.activity(3600.0)[iY]
x_burn = (1 - s14) * A0[iY] * hx + grow
r.kv("Xe-135 one hour after shutdown, with capture / ours", x_burn / x_ours, ".3f")
r.kv("Xe-135 share of the cloud kerma", cg[iY] / cg.sum(), ".3f")
r.kv("cloud kerma too high by", cg[iY] * (1 - x_burn / x_ours) / (cg.sum() - cg[iY] * (1 - x_burn / x_ours)), ".3f")
r.kv("iodine: 131 share of the effective dose", 13.5 * 2e-8 / eff, ".3f")
c.save(r, "l_i2_cloud")
