"""Lesson e-terz, last part: the bearing equation against five loaded footings on sand
(Briaud and Gibbens 1997, FHWA-RD-97-068, summary items 2 and 6, Table 4.3). Factors and
shape corrections: FHWA NHI-06-089, Tables 8-2 and 8-4. Also: how loose is our upper
bound of N_gamma (exact rough value 14.75 at 30 deg, table 2 of Han et al. 2016)."""
import math

import common as c
import model as m
from homayoun.report import Report

T = c.R("field_test")
D, g, phi = T["depth_m"], T["gamma"], T["phi_deg"]
Nq, Ng = T["Nq"], T["Ngamma"]
sq, sg = 1 + math.tan(math.radians(phi)), 0.6
r = Report()
r.line("square footings, D = %.2f m, gamma = %.1f kN/m3, phi = %.0f deg" % (D, g, phi))
r.line("Nq %.1f, Ngamma %.1f (table); shape factors sq %.3f, sg %.1f" % (Nq, Ng, sq, sg))
r.line("  B m    qu kPa   Q calc kN   Q(150 mm)   calc/meas   Q(25 mm)   Q25/Q150")
rat = []
for B, q150, q25 in zip(T["B_m"], T["Q150_kN"], T["Q25_kN"]):
    qu = g * D * Nq * sq + 0.5 * g * B * Ng * sg
    Q = qu * B * B
    rat.append(Q / q150)
    r.line(f"  {B:3.1f}   {qu:7.0f}   {Q:8.0f}   {q150:9.0f}   {Q / q150:9.2f}   {q25:8.0f}   {q25 / q150:8.2f}")
r.kv("friction angle that would match the 1 m footing", next(p / 10 for p in range(300, 500) if (lambda f: (g * D * m.nq_prandtl(f) * (1 + math.tan(math.radians(f))) + 0.5 * g * 2 * (m.nq_prandtl(f) + 1) * math.tan(math.radians(f)) * sg))(p / 10) >= T["Q150_kN"][0]), ".1f", "deg")
r.line()
F, L = c.R("footing"), c.R("soil_layers")
gm, gs = m.layer_gamma(L, 0, False), m.layer_gamma(L, 0, True)
q = gm * F["depth_m"]
ge = m.gamma_eff_water(gm, gs, L["z_water_m"] - F["depth_m"], F["B_m"])
p = F["column_kN_per_m"] / F["B_m"]
r.line("strip of the chapter: the same equation with three values of N_gamma")
NgUB = c.V()["Ng30_n8"]
fs = {}
for nm, N in (("exact, rough base", T["Ng30_exact"]), ("our upper bound", NgUB), ("table of the manual", T["Ng30_table"])):
    qu = q * m.nq_prandtl(30.0) + 0.5 * ge * F["B_m"] * N
    fs[nm] = (qu, qu / p)
    r.line(f"  {nm:<22} N {N:6.2f}  weight {0.5 * ge * F['B_m'] * N:6.1f}  qu {qu:6.1f} kPa  qu/p {qu / p:5.2f}")
r.kv("upper bound over exact, both without surcharge", NgUB / T["Ng30_exact"], ".3f")
lam = q / (ge * F["B_m"])
Nl = m.ngamma_surcharge(30.0, lam, T["Ng30_exact"], T["Ng30_max"])
quL = q * m.nq_prandtl(30.0) + 0.5 * ge * F["B_m"] * Nl
r.line()
r.line("the surcharge changes the zone: N_gamma depends on lambda = q/(gamma B)")
for x, tab in ((0.1, 18.02), (1.0, 23.89), (10.0, 28.94)):
    r.line(f"  lambda {x:5.1f}   formula {m.ngamma_surcharge(30.0, x, T['Ng30_exact'], T['Ng30_max']):6.2f}   table of the paper {tab:6.2f}")
r.kv("lambda of our strip", lam, ".3f")
r.kv("N_gamma for it", Nl, ".2f")
r.kv("qu", quL, ".0f", "kPa")
r.kv("qu/p", quL / p, ".2f")
quB = m.ub_combined(30.0, 4, ge, q, F["B_m"])
r.kv("true upper bound of the pair, 4 blocks: qu", quB, ".0f", "kPa")
r.kv("  qu/p", quB / p, ".2f")
r.line("surcharge ratio of the field footings, D/B: " + ", ".join(f"{D / B:.2f}" for B in T["B_m"]))
r.line("three terms with the angles 27, 30, 33 deg (upper bound, 4 blocks; 8 at 30)")
qph = {}
for ph in (27.0, 30.0, 33.0):
    n1, n2 = m.nq_prandtl(ph), NgUB if ph == 30.0 else m.ub_factor(ph, 4, "gamma", True, restarts=2)[0]
    qph[ph] = q * n1 + 0.5 * ge * F["B_m"] * n2
    r.line(f"  {ph:3.0f}  Nq {n1:6.2f}  Ngamma {n2:6.2f}  qu {qph[ph]:6.1f}")
r.save(c.out("l_e_fieldtest"))
c.publish(lam_strip=lam, Ng_lam=Nl, qu_lam=quL, fs_lam=quL / p, qu_pair=quB, fs_pair=quB / p, fs_exact=fs["exact, rough base"][1], qu_exact=fs["exact, rough base"][0], fs_table=fs["table of the manual"][1], ng_ratio=NgUB / T["Ng30_exact"], field_min=min(rat), field_max=max(rat))
