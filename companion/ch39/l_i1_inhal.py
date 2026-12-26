"""Lesson i1: inhalation.  Intake = breathing rate x time-integrated air
concentration.  Dose per Bq from one-organ models built from teaching
parameters (A-772, A-773); the book holds no ICRP inhalation coefficient."""
import math

import chain as ch
import common as c
from common import Report, data, m

net = ch.network()
th = c.reg("dose_model.thyroid")
wT = data.reg("icrp103.w_T")["thyroid"]
breath = float(data.reg("ch35.intake")["breathing_m3_per_h"])
r = Report()
r.kv("breathing rate (Chapter 35 register)", breath, ".2f", "m3/h")
r.kv("thyroid w_T (ICRP 103, Chapter 35 register)", wT, ".2f")
r.line()
r.line("Thyroid absorbed dose per Bq inhaled, one-organ model")
rows = []
for nm in ("I-131", "I-132", "I-133", "I-134", "I-135"):
    i = net.index(nm)
    tl = math.log(2.0) / net.lam[i] / 86400.0
    d, te = m.thyroid_dose_per_bq_intake(tl, float(net.e_lp[i]), float(net.e_em[i]), th)
    rows.append([nm, tl, te, float(net.e_lp[i]), float(net.e_em[i]), d, d * wT])
r.table(["nuclide", "T_phys d", "T_eff d", "E_beta", "E_gam", "Gy/Bq", "w_T x Gy/Bq"],
        rows, ["s", ".4g", ".4g", ".3f", ".3f", ".3e", ".3e"])
r.line("E_beta: mean beta energy per decay from the network; E_gam likewise")
r.line("w_T x thyroid dose is a FLOOR on the effective dose (other organs add)")
r.line()
r.line("published effective dose per Bq, adult, iodine vapour (GSR Part 3)")
co = c.reg("inhalation_public.effective")
r.table(["nuclide", "Sv/Bq", "ours w_T x D / published"],
        [[k, float(v), row[-1] / float(v)] for (k, v), row in zip(co.items(), rows)], ["s", ".2e", ".2f"])
r.line()
w60 = c.reg("inhalation_public.w_T_thyroid_of_coefficients")
r.line("Published coefficients rest on ICRP 60 weights; thyroid %.2f" % w60)
r.line("Like for like; the delay blood -> thyroid tested ALONE, lb/(lb+lam),")
r.line("for three ASSUMED half-times (no source opened)")
q = []
for (k, v_), row in zip(co.items(), rows):
    lam_ = net.lam[net.index(k)] * 3600
    base = row[-2] * w60 / float(v_)
    q.append([k, base] + [base * (math.log(2) / T) / (math.log(2) / T + lam_) for T in (2.0, 4.0, 8.0)])
r.table(["nuclide", "model/published", "2 h", "4 h", "8 h"], q, ["s"] + [".2f"] * 4)
r.line()
# check by hand for I-131
i = net.index("I-131")
tl = math.log(2.0) / net.lam[i] / 86400.0
te = tl * th["biological_half_life_d"] / (tl + th["biological_half_life_d"])
lam_e = math.log(2.0) / (te * 86400.0)
e_abs = float(net.e_lp[i]) + th["gamma_absorbed_fraction"] * float(net.e_em[i])
hand = th["uptake_fraction"] / lam_e * e_abs * m.MEV / th["mass_kg"]
r.line("I-131 by hand: f/lam_eff x E_abs x 1.602e-13 / m_T")
r.kv("  T_eff", te, ".4f", "d")
r.kv("  decays in the thyroid per Bq", th["uptake_fraction"] / lam_e, ".4e")
r.kv("  absorbed energy per decay", e_abs, ".4f", "MeV")
r.kv("  dose", hand, ".4e", "Gy/Bq")
r.line()
ow = c.reg("dose_model.inhalation_other")
j = net.index("Cs-137"); jb = net.index("Ba-137m") if "Ba-137m" in net.names else None
r.line("Cs-137 whole-body model: retained fraction %.2f, T_eff %.0f d (teaching)"
       % (ow["retained_fraction"], ow["effective_half_life_d"]))
if jb is not None:
    e_beta = float(net.e_lp[j]) + ow["ba137m_branch"] * float(net.e_lp[jb])
    e_gam = float(net.e_em[j]) + ow["ba137m_branch"] * float(net.e_em[jb])
    lam_e = math.log(2.0) / (ow["effective_half_life_d"] * 86400.0)
    dcs = ow["retained_fraction"] / lam_e * (e_beta + ow["photon_absorbed_fraction"] * e_gam) \
        * m.MEV / ow["whole_body_mass_kg"]
    r.kv("  E_beta, E_gamma per Cs-137 decay", f"{e_beta:.3f}, {e_gam:.3f}", "", "MeV")
    r.kv("  whole-body dose", dcs, ".3e", "Gy/Bq")
c.save(r, "l_i1_inhal")
