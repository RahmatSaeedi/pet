r"""Lessons d4-d5: activation of concrete (Co-60 from Co-59 and, with teaching constants, Eu-152 from Eu-151),
depth profile, epithermal share and the decay after shutdown.  The thermal flux is Chapter 32's key."""
import math

import common as c
import model as m

r = c.Report()
YR = 365.25 * 86400.0
phi = c.ho(32,
           "vault.thermal_flux.room_balance") * c.ACT["surface_flux_factor"]
duty = c.ACT["hours_per_year"] * 3600.0 / YR
T = c.ACT["years"] * YR
lamCo = c.lam_half("Co-60")
lamEu = m.decay_const(c.EU["half_life_a"] * YR)
sCo = c.NUC["neutron_xs"]["nuclides"]["Co-59"]["sigma_g"]["value"]
I0Co = c.NUC["neutron_xs"]["nuclides"]["Co-59"]["I_g"]["value"]
sEu = c.EU["sigma_b"]
r.kv("thermal flux at the wall (Chapter 32 key)", phi, ".4e", "n/(cm2 s)")
r.kv("duty: beam hours per year / hours per year", duty, ".5f")
r.kv("Co-60 half-life (book data)", math.log(2) / lamCo / YR, ".4f", "a")
r.kv("Eu-152 half-life (Chapter 22 library)", c.EU["half_life_a"], ".2f", "a")
r.kv("Co-59 sigma_0 (Atlas via PM2012, book data)", sCo, ".2f", "b")
r.kv("Co-59 I_0 (book data)", I0Co, ".1f", "b")
r.kv("I_0 / sigma_0 of Co-59", I0Co / sCo, ".4f")
r.line()
# [start: act]
nCo = {k: m.atoms_per_g(c.TRC["co_" + k],
                        c.AW["Co"]) for k in ("ordinary", "selected")}
nEu = {k: m.atoms_per_g(c.TRC["eu_" + k], c.EU["atomic_weight"],
                       c.EU["abundance_Eu151"])
       for k in ("ordinary", "selected")}
r.kv("Co-59 atoms per g, ordinary", nCo["ordinary"], ".4e")
r.kv("Eu-151 atoms per g, ordinary", nEu["ordinary"], ".4e")
res = {}
for k in ("ordinary", "selected"):
    aCo = m.activity_after(nCo[k], sCo, phi, lamCo, T, duty)
    aEu = m.activity_after(nEu[k], sEu, phi, lamEu, T, duty)
    res[k] = (aCo, aEu)
    r.kv(f"Co-60 at the surface after {c.ACT['years']} a, {k}", aCo, ".4e",
         "Bq/g")
    r.kv(f"Eu-152 at the surface after {c.ACT['years']} a, {k}", aEu, ".4e",
         "Bq/g")
r.kv("ratio ordinary/selected, Co-60", res["ordinary"][0] / res["selected"][0],
     ".3f")
r.kv("ratio Eu-152 / Co-60 (ordinary)",
     res["ordinary"][1] / res["ordinary"][0], ".4f")
# where the beam hours sit inside each year: two extremes bracket the duty
# average
t_on = c.ACT["hours_per_year"] * 3600.0
Rfull = nCo["ordinary"] * sCo * 1e-24 * phi
A_start = 0.0
for _ in range(int(c.ACT["years"])):
    A_start = (A_start * math.exp(-lamCo * YR)
               + Rfull * (-math.expm1(-lamCo * t_on))
               * math.exp(-lamCo * (YR - t_on)))
A_end = A_start * math.exp(lamCo * (YR - t_on))
r.kv("Co-60, hours at the START of each year", A_start, ".4e", "Bq/g")
r.kv("Co-60, duty average", res["ordinary"][0], ".4e", "Bq/g")
r.kv("Co-60, hours at the END of each year", A_end, ".4e", "Bq/g")
r.kv("  average above the start-of-year case",
     (res["ordinary"][0] / A_start - 1) * 100, ".2f", "%")
r.kv("  average below the end-of-year case",
     (1 - res["ordinary"][0] / A_end) * 100, ".2f", "%")
# [end: act]
# thermal-only linear estimate (lam t << 1) for the hand check
lin = nCo["ordinary"] * sCo * 1e-24 * phi * duty * lamCo * T
r.kv("Co-60 linear estimate N sigma phi duty lam T", lin, ".4e", "Bq/g")
r.kv("  linear / exact", lin / res["ordinary"][0], ".5f")
r.line()
r.line("epithermal share: sigma_eff = sigma_0 (1 + (I_0/sigma_0)/f)")
rowsE = []
for f in c.EU["f_epi_grid"]:
    eCo = I0Co / sCo / f
    eEu = c.EU["I0_over_sigma0"] / f
    rowsE.append((f, eCo * 100, eEu * 100))
r.table(["f = phi_th/phi_epi", "Co-60 +%", "Eu-152 +%"],
        [list(x) for x in rowsE], [".0f", ".2f", ".2f"])
r.save(c.out("l_conc"))
r = c.Report()
# [start: depth]
# depth profile
lam_a = c.ACT["lambda_act_cm"]
r.line()
a0 = res["ordinary"][0]
r.kv("profile length (A-1166)", lam_a, ".1f", "cm")
for x in (0.0, 15.0, 30.0, 45.0, 60.0, 100.0):
    r.kv(f"Co-60 at depth {x:.0f} cm", m.depth_profile(a0, lam_a, x), ".4e",
         "Bq/g")
for x in c.DEC["layers_cm"]:
    r.kv(f"share of all activation within {x:.0f} cm",
         m.share_fraction_in_layer(x, lam_a), ".4f")
# total activity per unit wall area (Bq/cm2) = a0 * rho * lam_a
r.kv("activity per cm2 of wall surface, Co-60 ordinary",
     a0 * c.CONC_RHO * lam_a, ".4e", "Bq/cm2")
# decay after shutdown
r.line()
ref = c.DEC["reference_Bq_g"]
for k in ("ordinary", "selected"):
    for nuc, lam, a in (("Co-60", lamCo, res[k][0]),
                        ("Eu-152", lamEu, res[k][1])):
        r.kv(f"time to fall to {ref:g} Bq/g at the surface: {nuc}, {k}",
             m.decay_time_to_reference(a, ref, lam) / YR, ".2f", "a")
# removal depth: where the profile falls to the classroom reference
# concentration (each nuclide on its own)
r.line()
for nuc, aa in (("Co-60", res["ordinary"][0]), ("Eu-152", res["ordinary"][1])):
    r.kv(f"removal depth, {nuc}, ordinary, no wait",
         m.removal_depth_cm(aa, ref, lam_a), ".2f", "cm")
for la in (10.0, 15.0, 20.0, 30.0):
    r.kv(f"removal depth, Eu-152, profile length {la:.0f} cm",
         m.removal_depth_cm(res["ordinary"][1], ref, la), ".2f", "cm")
# growth with time: surface activity vs years
r.line()
rowsY = []
for y in (1, 2, 5, 10, 20, 30, 40):
    rowsY.append((y, m.activity_after(nCo["ordinary"], sCo, phi, lamCo, y * YR,
                                      duty),
                  m.activity_after(nEu["ordinary"], sEu, phi, lamEu, y * YR,
                                   duty)))
r.table(["years", "Co-60 Bq/g", "Eu-152 Bq/g"], [list(x) for x in rowsY],
        [".0f", ".3e", ".3e"])
r.kv("saturation Co-60 (T -> infinity)",
     nCo["ordinary"] * sCo * 1e-24 * phi * duty, ".4e", "Bq/g")
r.kv("saturation Eu-152 (T -> infinity)",
     nEu["ordinary"] * sEu * 1e-24 * phi * duty, ".4e", "Bq/g")
# [end: depth]
r.save(c.out("l_depth"))
# ---- a second model of the depth: fast neutrons slow down in the wall, slow ones diffuse (constants of Chapters 32, 33)
from homayoun.chapters import load  # noqa: E402
r = c.Report()
l33 = load(33, "l_neutron")
con = l33.slow_case(l33.concrete_fractions(l33.H_NIST), float(c.VAULT["concrete_density"]))
D, kap, sR = con["D"], con["kappa"], con["sig_r"]
M32 = load(32, "model")
Aw = 2.0 * (c.INTERIOR[0] * c.INTERIOR[1] + c.INTERIOR[0] * c.INTERIOR[2] + c.INTERIOR[1] * c.INTERIOR[2]) * 1e4
J0 = c.S_MAIN / Aw
r.kv("D, kappa, Sigma_R of the concrete", f"{D:.4f} cm, {kap:.4f} /cm, {sR:.4f} /cm", "", "")
r.kv("fast neutrons per cm2 of inner surface", J0, ".4e", "1/(cm2 s)")
V = {"kappa": kap, "sR": sR, "D": D}
import numpy as np  # noqa: E402
xs = np.arange(0.0, 100.01, 0.25)
prof = {}
for nm, back in (("with the slow neutrons of the room", 1.0), ("no slow neutrons from the room", 0.0)):
    A1, B = m.two_group_wall(J0, back * phi / 4.0, sR, kap, D)
    y = A1 * np.exp(-kap * xs) + B * np.exp(-sR * xs)
    prof[nm] = y / phi
    i = int(y.argmax())
    V[nm + " layers"] = [float(m._trapz(y[(xs >= a_) & (xs <= b_)], xs[(xs >= a_) & (xs <= b_)])) / phi / (lam_a * (math.exp(-a_ / lam_a) - math.exp(-b_ / lam_a))) for a_, b_ in ((0, 10), (10, 20), (20, 40), (40, 100))]
    r.kv(nm + ": over one exponential in 0-10, 10-20, 20-40, 40-100 cm", str([round(x, 2) for x in V[nm + " layers"]]), "", "")
    r.kv(nm + ": at the face, peak, depth of the peak", f"{y[0] / phi:.3f}, {y[i] / phi:.3f} x the room flux, {xs[i]:.2f} cm", "", "")
    integ = float(m._trapz(y, xs)) / phi
    r.kv("  integral over depth / room flux (one exponential: 15 cm)", integ, ".2f", "cm")
    dec = math.log(2.0) * 10.0 / math.log(float(np.interp(20.0, xs, y)) ** 1 / float(np.interp(30.0, xs, y))) if y[-1] > 0 else 0.0
    r.kv("  halving depth between 20 and 30 cm", dec, ".2f", "cm")
    V[nm] = dict(face=float(y[0] / phi), peak=float(y[i] / phi), xpeak=float(xs[i]), integral=integ)
# the wall that faces the target at 2 m: the fast neutrons that arrive there against the mean over the surface
face = Aw / (4 * math.pi * (float(c.SRC34["r_in_m"]) * 100) ** 2)
A1f, Bf = m.two_group_wall(J0 * face, phi / 4.0, sR, kap, D)
yf = A1f * np.exp(-kap * xs) + Bf * np.exp(-sR * xs)
i = int(yf.argmax())
V["facing"] = dict(share=face, face=float(yf[0] / phi), peak=float(yf[i] / phi), xpeak=float(xs[i]), over=float(yf[i] / yf[0] - 1))
r.kv("wall facing the target: fast share, face, peak, depth, peak over face", ", ".join(f"{x:.3f}" for x in V["facing"].values()), "", "")
y = prof["with the slow neutrons of the room"]
FMAX = c.PHI_ALL["model"] / c.PHI
V["flux_ratio"] = {k: x / c.PHI for k, x in c.PHI_ALL.items()}
V["phi_all"] = c.PHI_ALL
for lab, scale in (("base flux", 1.0), ("flux x 2", 2.0), ("flux x max", FMAX)):
    a0E = res["ordinary"][1] * scale
    one = m.removal_depth_cm(a0E, ref, lam_a)
    above = xs[a0E * y > ref]
    two = float(above.max()) if len(above) else 0.0
    a0C = res["ordinary"][0] * scale
    tot = (a0E + a0C) / ref                                   # sum rule: each nuclide over its reference, added
    area = float(c.DEC["area_fraction_active"]) * (2 * (c.INTERIOR[0] + c.INTERIOR[1]) * c.INTERIOR[2] + c.INTERIOR[0] * c.INTERIOR[1])
    ab2 = xs[tot * y > 1.0]
    sm, two_s = m.removal_depth_cm(tot, 1.0, lam_a), float(ab2.max()) if len(ab2) else 0.0
    # waiting years until the sum falls to 1
    lo_, hi_ = 0.0, 300.0
    for _ in range(80):
        mid_ = 0.5 * (lo_ + hi_)
        lo_, hi_ = (mid_, hi_) if (a0E * math.exp(-lamEu * mid_ * YR) + a0C * math.exp(-lamCo * mid_ * YR)) / ref > 1.0 else (lo_, mid_)
    V["remove." + lab] = [a0E, one, two]
    V["sum." + lab] = dict(scale=scale, co=a0C, eu=a0E, tot=tot, depth=sm, two=two_s, m3=area * sm / 100, t=area * sm / 100 * c.CONC_RHO,
                           t_eu=area * one / 100 * c.CONC_RHO, wait=0.5 * (lo_ + hi_), area=area)
    r.kv(f"sum rule, {lab}", ", ".join(f"{k} {x:.3f}" for k, x in V["sum." + lab].items()), "", "")
    r.kv(f"Eu-152, {lab}: surface; depth to 1 Bq/g, one exponential; two groups", f"{a0E:.2f} Bq/g; {one:.1f}; {two:.1f} cm", "", "")
r.save(c.out("l_profile"))
V["co"], V["eu"] = res["ordinary"]
# cobalt day by day: 20 years of 50 weeks, 5 days a week, 2 h a day
hday = c.ACT["hours_per_year"] / 250.0


def daily(lam_, hd):
    a_, gain = 0.0, Rfull * -math.expm1(-lam_ * hd * 3600.0)
    for _y in range(int(c.ACT["years"])):
        for wk in range(50):
            for dd_ in range(5):
                a_ = a_ * math.exp(-lam_ * (hd * 3600.0)) + gain
                a_ *= math.exp(-lam_ * ((24.0 if dd_ < 4 else 72.0) - hd) * 3600.0)
        a_ *= math.exp(-lam_ * (YR - 350 * 86400.0))
    return a_


V["daily"] = [daily(lamCo, hday), daily(lamCo, 2 * hday)]
print("cobalt day by day, 2 h and 4 h:", V["daily"], "mean rate:", res["ordinary"][0])
V["co_s"], V["eu_s"] = res["selected"]
V["years"] = {str(int(a)): [b, d] for a, b, d in rowsY}
V["years_co_to_1"] = m.decay_time_to_reference(res["ordinary"][0], ref, lamCo) / YR
V["years_eu_to_1"] = m.decay_time_to_reference(res["ordinary"][1], ref, lamEu) / YR
V["sat"] = [nCo["ordinary"] * sCo * 1e-24 * phi * duty, nEu["ordinary"] * sEu * 1e-24 * phi * duty]
V["nCo"], V["nEu"], V["sCo"], V["phi"], V["duty"] = nCo["ordinary"], nEu["ordinary"], sCo, phi, duty
V["epi"] = {str(int(f)): [e1, e2] for f, e1, e2 in rowsE}
DD = c.os.path.join(c.ROOT, "diagrams", "data")
with open(c.os.path.join(DD, "ch59-depth.csv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("x,exp,two,fast\n")
    for x, t_, u_ in list(zip(xs, y, prof["no slow neutrons from the room"]))[::4]:
        if x <= 60:
            fh.write(f"{x:g},{math.exp(-x / lam_a):.5f},{t_:.5f},{u_:.5f}\n")
V["at"] = {str(d): [math.exp(-d / lam_a), float(np.interp(d, xs, y)), float(np.interp(d, xs, prof["no slow neutrons from the room"]))]
           for d in (0, 5, 10, 15, 20, 30, 40)}
with open(c.os.path.join(DD, "ch59-years.csv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("t,co,eu\n")
    for i in range(0, 121):                              # 20 years of beam, then 40 years of waiting
        t_ = 0.5 * i
        on = min(t_, 20.0)
        v = [m.activity_after(n_, s_, phi, l_, on * YR, duty) * math.exp(-l_ * max(0.0, t_ - 20.0) * YR)
             for n_, s_, l_ in ((nCo["ordinary"], sCo, lamCo), (nEu["ordinary"], sEu, lamEu))]
        fh.write(f"{t_:g},{v[0]:.5f},{v[1]:.5f}\n")
c.save_values("conc", V)
